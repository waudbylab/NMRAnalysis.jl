mutable struct R1rhoOffResExperiment <: AbstractExperiment
    spec::Any
    field_teslas::Float64
    sampleconcentrations::Dict{String,Float64}
    observed_intensities::Vector{Measurement{Float64}}  # rate fitted per offset, display only
    predicted_intensities::Vector{Float64}              # Bloch-McConnell rate per offset
    offsets_ppm::Vector{Float64}  # offsets for each data point (ppm)
    νSL::Float64      # νSL for each data point (Hz)
    TSL::Vector{Float64}      # spin-lock durations the decays were sampled at (s)

    # TSL × offset decay data (integration-normalised) and its noise level — what the fit
    # itself compares to; see residuals(::R1rhoOffResExperiment)
    rawintensities::Matrix{Float64}
    rawnoise::Float64

    calibration::B1Calibration  # νSL above, and the B₁ spread it is simulated with
end

function R1rhoOffResExperiment(filename; calibration=nothing)
    detail("Loading off-resonance R1rho experiment from $filename")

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
    "off_resonance" in annotations(spec, :features) ||
        throw(ArgumentError("Experiment $filename is not an off-resonance R1rho experiment"))

    # Read offsets
    offsets = annotations(spec, :r1rho, :offset)
    offsets_ppm = ppm(offsets, dims(spec, F1Dim))

    # Read spin-lock power
    nuc = nucleus(annotations(spec, :r1rho, :channel))
    cal = b1calibration(calibration, spec, nuc)
    # An off-resonance experiment sweeps the offset at one fixed spin-lock strength, so
    # several annotated powers mean this is not the experiment it says it is - an arrayed
    # power is the on-resonance experiment - and taking the first of them would analyse
    # every offset at the wrong field.
    fields = hz.(annotations(spec, :r1rho, :power), cal)
    length(fields) == 1 ||
        throw(ArgumentError("off-resonance R1rho experiment $filename annotates " *
                            "$(length(fields)) spin-lock powers; it takes exactly one, " *
                            "the offset being what is arrayed"))
    νSL = only(fields)

    # Read relaxation times
    TSL = annotations(spec, :r1rho, :duration)

    observed_intensities = zeros(length(offsets_ppm)) .± 0.0
    predicted_intensities = zeros(length(offsets_ppm))
    rawintensities = zeros(length(TSL), length(offsets_ppm))

    return R1rhoOffResExperiment(spec, field_teslas, sampleconcentrations(spec),
                                 observed_intensities, predicted_intensities,
                                 offsets_ppm, νSL, TSL, rawintensities, 0.0, cal)
end

function default_spin_params(expt::R1rhoOffResExperiment, nstates)
    fl = field_label(expt)
    δs = fill(expt.spec[1, :offsetppm], nstates)
    δs[2:end] .+= randn(nstates - 1)
    return [:delta => δs,
            Symbol("R2_", fl) => fill(10.0, nstates),
            Symbol("R1_", fl) => [1.5]]
end

function default_nuisance_params(expt::R1rhoOffResExperiment)
    return Pair{Symbol,Any}[]
end

function integrate!(expt::R1rhoOffResExperiment, peakppm, noiseppm, ppmwidth)
    spec = expt.spec

    # integrate noise region
    noiseselector = (noiseppm - ppmwidth / 2) .. (noiseppm + ppmwidth / 2)
    noise = std(vec(data(sum(spec[noiseselector, :, :]; dims=F1Dim))))

    # integrate signal region
    signalselector = (peakppm - ppmwidth / 2) .. (peakppm + ppmwidth / 2)
    integrals = sum(spec[signalselector, :, :]; dims=F1Dim)

    # normalise by max absolute value
    scale = maximum(abs, integrals)
    noise /= scale
    integrals /= scale
    expt.rawnoise = noise

    # fit exponential decay for each offset, purely to give a rate per condition for
    # display (plotresult!) — the joint fit itself compares rawintensities directly, see
    # residuals(::R1rhoOffResExperiment)
    expdecay(t, p) = @. p[1] * exp(-p[2] * t)
    p0 = [1.0, 5.0]

    for i in 1:length(expt.offsets_ppm)
        y = vec(data(integrals[1, i, :]))
        expt.rawintensities[:, i] .= y
        fitres = curve_fit(expdecay, expt.TSL, y, p0)
        R = coef(fitres)[2] ± stderrors(fitres)[2]
        expt.observed_intensities[i] = R
    end
end

"""
    simulate!(expt::R1rhoOffResExperiment, model, params)

Simulate R₁ρ at each spin-lock offset, averaged over the B₁ distribution the same way as
the on-resonance experiment: over the decays rather than the rates (see
[`b1rate`](@ref NMRAnalysis.b1rate)), matched at the mean of the sampled spin-lock
durations, and for the same reason - `residuals` compares the raw decay against a single
exponential of this rate.
"""
function simulate!(expt::R1rhoOffResExperiment, model, params)
    d = B1Distribution(expt.calibration)
    T = mean(expt.TSL)
    p = populations(model, params, expt)          # major state first
    major = [1; zeros(length(p) - 1)]

    for k in eachindex(expt.offsets_ppm)
        offset = expt.offsets_ppm[k]
        Ω = (offset - expt.spec[1, :offsetppm]) * expt.spec[1, :bf] * 1e-6
        θnom = atan(expt.νSL, Ω)

        expt.predicted_intensities[k] = b1rate(d, expt.νSL, T) do ν
            L = liouvillian(model, params, expt, offset, ν)
            θ = θnom * ν / expt.νSL
            u = [sin(θ), 0, cos(θ)]     # tilt vector for this νSL, offset, and B₁
            ρ0 = kron([p...], u)
            e = kron(major, u)
            return -dot(e, ρ0) / dot(e, L \ ρ0)
        end
    end
end

"""
    experimentinfo(expt::R1rhoOffResExperiment) -> Vector{Pair{String,String}}

Acquisition parameters worth recording alongside a saved fit (see
`_save_results`): field strength, spin-lock strength, and offset range.
"""
function experimentinfo(expt::R1rhoOffResExperiment)
    return ["Type" => "Off-resonance R1ρ",
            "Field" => _format_field(expt.field_teslas),
            "Spin-lock strength" => "$(round(expt.νSL; digits=1)) Hz",
            "B₁ calibration" => string(expt.calibration),
            "Offsets" =>
                "$(length(expt.offsets_ppm)) points, " *
                "$(round(minimum(expt.offsets_ppm); digits=3)) to " *
                "$(round(maximum(expt.offsets_ppm); digits=3)) ppm"]
end

function plotresult!(gl, expt::R1rhoOffResExperiment, fitresult; axiskw=(;))
    yobs = expt.observed_intensities
    ypred = expt.predicted_intensities
    x = expt.offsets_ppm
    sortidx = sortperm(x)
    params_value = fitresult.params_value
    wres = ratewres(expt)

    title = "Off-resonance R₁ρ ($(Int(round(expt.νSL; digits=0))) Hz)"
    ax1, ax2 = resultpanels!(gl; xlabel="Spin-lock offset / ppm", ylabel="R₁ρ / s⁻¹",
                             title=title, xreversed=true, axiskw=axiskw)

    vlines!(ax1, params_value.spin.delta; color=palettecolor(3), linestyle=:dash)
    hlines!(ax1, [0.0]; color=:black, linewidth=0.5)
    measured!(ax1, x, yobs; color=palettecolor(1))
    lines!(ax1, x[sortidx], ypred[sortidx]; color=palettecolor(2), linewidth=1.5)

    residualbands!(ax2)
    vlines!(ax2, params_value.spin.delta; color=palettecolor(3), linestyle=:dash)
    scatter!(ax2, x, wres; color=palettecolor(1), markersize=6)
    ylims!(ax2, -maximum(abs, wres) * 1.2, maximum(abs, wres) * 1.2)
    return ax1, ax2
end
