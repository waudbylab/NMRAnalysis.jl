mutable struct R1rhoOnResExperiment <: AbstractExperiment
    spec::Any
    field_teslas::Float64
    sampleconcentrations::Dict{String,Float64}
    observed_intensities::Vector{Measurement{Float64}}  # rate fitted per νSL, display only
    predicted_intensities::Vector{Float64}              # Bloch-McConnell rate per νSL

    νSL::Vector{Float64}      # νSL for each data point (Hz)
    TSL::Vector{Float64}      # spin-lock durations the decays were sampled at (s)

    # TSL × νSL decay data (integration-normalised) and its noise level — what the fit
    # itself compares to; see residuals(::R1rhoOnResExperiment)
    rawintensities::Matrix{Float64}
    rawnoise::Float64

    calibration::B1Calibration  # νSL above, and the B₁ spread it is simulated with
end

function R1rhoOnResExperiment(filename; calibration=nothing)
    detail("Loading on-resonance R1rho experiment from $filename")

    spec = loadnmr(filename)
    hasannotations(spec) ||
        throw(ArgumentError("R1rho experiment $filename must have annotations"))

    field_teslas = 2π * metadata(spec, 1, :bf) /
                   gyromagneticratio(metadata(spec, 1, :nucleus))
    field_teslas = round(field_teslas; digits=2)

    "1d" in annotations(spec, :experiment_type) ||
        throw(ArgumentError("Experiment $filename is not a 1D experiment"))
    "r1rho" in annotations(spec, :experiment_type) ||
        throw(ArgumentError("Experiment $filename is not an R1rho experiment"))
    "on_resonance" in annotations(spec, :features) ||
        throw(ArgumentError("Experiment $filename is not an on-resonance R1rho experiment"))

    # Read spin-lock powers and convert to Hz
    powers = annotations(spec, :r1rho, :power)
    nuc = nucleus(annotations(spec, :r1rho, :channel))
    cal = b1calibration(calibration, spec, nuc)
    νSL = hz.(powers, cal)

    # Read relaxation times
    TSL = annotations(spec, :r1rho, :duration)

    observed_intensities = zeros(length(νSL)) .± 0.0
    predicted_intensities = zeros(length(νSL))
    rawintensities = zeros(length(TSL), length(νSL))

    return R1rhoOnResExperiment(spec, field_teslas, sampleconcentrations(spec),
                                observed_intensities, predicted_intensities, νSL, TSL,
                                rawintensities, 0.0, cal)
end

function default_spin_params(expt::R1rhoOnResExperiment, nstates)
    fl = field_label(expt)
    δs = fill(expt.spec[1, :offsetppm], nstates)
    δs[2:end] .+= randn(nstates - 1)
    return [:delta => δs,
            Symbol("R2_", fl) => fill(10.0, nstates),
            Symbol("R1_", fl) => [1.5]]
end

function default_nuisance_params(expt::R1rhoOnResExperiment)
    return Pair{Symbol,Any}[]
end

# integrate peak and fit to exponential to determine R1rho rates
function integrate!(expt::R1rhoOnResExperiment, peakppm, noiseppm, ppmwidth)
    spec = expt.spec

    # integrate noise region
    noiseselector = (noiseppm - ppmwidth / 2) .. (noiseppm + ppmwidth / 2)
    n = sum(spec[noiseselector, :, :]; dims=F1Dim)

    noise = vec(data(n))
    noise = std(noise)

    # integrate signal region
    signalselector = (peakppm - ppmwidth / 2) .. (peakppm + ppmwidth / 2)
    integrals = sum(spec[signalselector, :, :]; dims=F1Dim)

    # normalise by max absolute value
    scale = maximum(abs, integrals)
    noise /= scale
    integrals /= scale
    expt.rawnoise = noise

    # fit to exponential decays, purely to give a rate per condition for display
    # (plotresult!) — the joint fit itself compares rawintensities directly, see
    # residuals(::R1rhoOnResExperiment)
    expdecay(t, p) = @. p[1] * exp(-p[2] * t)
    p0 = [1.0, 20.0]

    for i in 1:length(expt.νSL)
        y = vec(data(integrals[1, i, :]))
        expt.rawintensities[:, i] .= y
        fitres = curve_fit(expdecay, expt.TSL, y, p0)
        R = coef(fitres)[2] ± stderrors(fitres)[2]
        expt.observed_intensities[i] = R
    end
end

"""
    simulate!(expt::R1rhoOnResExperiment, model, params)

Simulate R₁ρ at each spin-lock strength, averaged over the B₁ distribution.

A spread of B₁ gives a spread of rates, so the decay is a sum of exponentials, and what
`residuals` compares the data against is a single exponential of this rate with I₀
profiled out. The rate handed to it is therefore the apparent one a monoexponential fit
would report, obtained by averaging the decays and converting back (see
[`b1rate`](@ref NMRAnalysis.b1rate)) rather than by averaging the rates. It is matched at
the mean of the sampled spin-lock durations, which makes it a first-order match: now that
the residual sees the raw decay, building the sum of exponentials there instead would be
exact.
"""
function simulate!(expt::R1rhoOnResExperiment, model, params)
    spinlock_ppm = params.spin.delta[1]
    d = B1Distribution(expt.calibration)
    T = mean(expt.TSL)
    p = collect(populations(model, params, expt))  # major state first
    major = [1; zeros(length(p) - 1)]

    for k in eachindex(expt.νSL)
        # Observable-projected mean lifetime: aligned major-state magnetisation after a
        # hard 90° pulse, whose flip angle scales with B₁ in the same way as the spin-lock.
        expt.predicted_intensities[k] = b1rate(d, expt.νSL[k], T) do ν
            L = liouvillian(model, params, expt, spinlock_ppm, ν)
            θ = (π / 2) * ν / expt.νSL[k]
            u = [sin(θ), 0, cos(θ)]
            ρ0 = kron(p, u)
            e = kron(major, u)
            return -dot(e, ρ0) / dot(e, L \ ρ0)
        end
    end
end

"""
    experimentinfo(expt::R1rhoOnResExperiment) -> Vector{Pair{String,String}}

Acquisition parameters worth recording alongside a saved fit (see
`_save_results`): field strength and spin-lock strength range.
"""
function experimentinfo(expt::R1rhoOnResExperiment)
    return ["Type" => "On-resonance R1ρ",
            "Field" => _format_field(expt.field_teslas),
            "B₁ calibration" => string(expt.calibration),
            "Spin-lock strengths" =>
                "$(length(expt.νSL)) points, " *
                "$(round(minimum(expt.νSL); digits=1)) to " *
                "$(round(maximum(expt.νSL); digits=1)) Hz"]
end

function plotresult!(gl, expt::R1rhoOnResExperiment, fitresult; axiskw=(;))
    yobs = expt.observed_intensities
    ypred = expt.predicted_intensities
    x = expt.νSL
    sortidx = sortperm(x)
    wres = ratewres(expt)

    ax1, ax2 = resultpanels!(gl; xlabel="Spin-lock strength / Hz", ylabel="R₁ρ / s⁻¹",
                             title="On-resonance R₁ρ", axiskw=axiskw)

    hlines!(ax1, [0.0]; color=:black, linewidth=0.5)
    measured!(ax1, x, yobs; color=palettecolor(1))
    lines!(ax1, x[sortidx], ypred[sortidx]; color=palettecolor(2), linewidth=1.5)

    residualbands!(ax2)
    scatter!(ax2, x, wres; color=palettecolor(1), markersize=6)
    ylims!(ax2, -maximum(abs, wres) * 1.2, maximum(abs, wres) * 1.2)
    return ax1, ax2
end
