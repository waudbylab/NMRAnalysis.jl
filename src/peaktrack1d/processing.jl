# Time-domain data, and how they become the spectra shown.

"""
    Processing(fids; lb=1.0, zerofill=2, solvent=:auto, phase=:auto, prompt=false)

Time-domain data and how they become the spectra shown: one FID per experiment (1D or
pseudo-2D), exponential line broadening `lb` (Hz, adjustable afterwards), zero-filling,
solvent suppression as in `autoprocess`, and one `(p0, p1)` phase correction per
experiment (degrees, TopSpin's convention) with where it came from:

- `:auto`: `autoprocess`'s automatic phasing
- `:refit`: the zero-order phase fitted with the first-order phase fixed at the series
  median, where automatic phasing failed or gave an outlying first-order phase
- `:neighbours`: the zero-order phase of the neighbouring experiments, where the refit
  failed too, or where the zero-order phase was far from the rest of the series (see
  [`fixphases!`](@ref))
- `:none`: no phase could be found for any experiment in the series
- `:pdata`: PHC0 and PHC1 from the experiment's processed data, which are used as they
  are and never repaired
- `:given`: passed in, or read from a `processing.csv`

`phase` is `:auto`, `:pdata`, a vector of `(p0, p1)` pairs, or the path of a
`processing.csv` written by an earlier analysis. Phases are found once; changing the line
broadening reprocesses with them, since an exponential window does not change the phase.
With `prompt=true`, automatic phases that look wrong are put to the user, one by one, before
anything is changed.
"""
struct Processing
    fids::Vector{NMRData}
    phases::Vector{NTuple{2,Float64}}
    phasing::Vector{Symbol}
    zerofill::Int
    solvent::Any
    lb::Observable{Float64}
end

function Processing(fids::AbstractVector{<:NMRData}; lb=1.0, zerofill=2, solvent=:auto,
                    phase=:auto, prompt::Bool=false)
    fids = collect(NMRData, fids)
    phases, phasing = initialphases(fids, phase; window=ExponentialWindow(lb), zerofill,
                                    solvent, prompt)
    return Processing(fids, phases, phasing, zerofill, solvent, Observable(Float64(lb)))
end

function initialphases(fids, phase::Symbol; kw...)
    phase === :auto && return autophases(fids; kw...)
    phase === :pdata && return pdataphases(fids; kw...)
    return throw(ArgumentError("phase must be :auto, :pdata, a vector of (p0, p1) pairs or the " *
                               "path of a processing.csv file, not :$phase"))
end

function initialphases(fids, phases::AbstractVector; kw...)
    length(phases) == length(fids) ||
        throw(DimensionMismatch("$(length(phases)) phases for $(length(fids)) experiments"))
    return [(Float64(p[1]), Float64(p[2])) for p in phases], fill(:given, length(fids))
end

function initialphases(fids, path::AbstractString; kw...)
    return initialphases(fids, readphases(path); kw...)
end

function autophases(fids; prompt=false, kw...)
    phases = map(enumerate(fids)) do (k, fid)
        @info "Autophasing experiment $k of $(length(fids))"
        return autophase1(fid; kw...)
    end
    phasing = [isnothing(p) ? :failed : :auto for p in phases]
    return fixphases!(phases, phasing, fids; prompt, kw...)
end

"""
The phases `autoprocess` settles on for one FID, or `nothing` where it finds no line to
phase by and leaves the spectrum unphased.
"""
function autophase1(fid; window, zerofill, solvent)
    spec = autoprocess(fid; window, zerofill, solvent, phase=:auto)
    ph = metadata(dims(spec, 1), :phase)
    return isnothing(ph) ? nothing : (Float64(ph.p0), Float64(ph.p1))
end

"""
PHC0 and PHC1 from each experiment's `pdata/1/procs`, falling back to automatic phasing
where there is none. Stored phases are what the user asked for and are never repaired, even
where one is far from the rest of the series, as for a spectrum that is genuinely inverted;
only the experiments phased automatically in their place are checked.
"""
function pdataphases(fids; prompt=false, kw...)
    phases = Union{Nothing,NTuple{2,Float64}}[]
    phasing = Symbol[]
    for (k, fid) in enumerate(fids)
        procs = joinpath(dirname(string(something(fid[:filename], ""))), "pdata", "1",
                         "procs")
        if isfile(procs)
            dic = loadjdx(procs)
            push!(phases, (Float64(dic[:phc0]), Float64(dic[:phc1])))
            push!(phasing, :pdata)
        else
            @warn "No processed data for experiment $k, so it was phased automatically" procs
            ph = autophase1(fid; kw...)
            push!(phases, ph)
            push!(phasing, isnothing(ph) ? :failed : :auto)
        end
    end
    keep = findall(==(:pdata), phasing)
    return fixphases!(phases, phasing, fids; keep, prompt, kw...)
end

"Smallest departure (degrees) from the series median that marks a first-order phase as wrong."
const P1TOLERANCE = 15.0

"Smallest departure (degrees) from the rest of the series that marks a zero-order phase as wrong."
const P0TOLERANCE = 45.0

"""
    fixphases!(phases, phasing, fids; window, zerofill, solvent, keep=Int[], prompt=false)
        -> (phases, phasing)

Repair the phases of a series where automatic phasing failed (`nothing`) or went astray,
using the rest of the series.

Residual first-order phase comes from the acquisition (the digital filter's group delay,
the pre-scan delay, the excitation pulse) and not from the sample, so across a series
recorded with the same parameters it barely varies, while the zero-order phase follows the
receiver, the tuning and the temperature. A phasing that has settled on a wrong first-order
phase, getting one line right and another wrong, therefore stands out from the series median
(see [`p1outliers`](@ref)), and its zero-order phase is fitted again with the first-order
phase fixed at the median.

The zero-order phase follows the sample, but within a series it varies by tens of degrees at
most, so one far from the rest (see [`p0outliers`](@ref)) has been phased by the wrong
feature, often settling near the opposite sign, when a single line is too broad or weak to
dominate the fit. It takes the zero-order phase of its neighbours in the series, with the
first-order phase at the median.

Automatic phasing fails outright when a spectrum has no line strong enough to phase by,
which happens to a single line broadened by exchange near a pKa or a binding midpoint. Its
zero-order phase is then fitted the same way at a lower signal-to-noise threshold, and
failing that taken from the neighbouring experiments in the series.

The experiments in `keep` have phases that were chosen and not found, so they are never
changed, though they still count towards the series median and centre. With `prompt=true`,
each outlying zero-order phase is put to the user to keep or replace, since a spectrum that
is genuinely inverted looks just like one phased the wrong way round.
"""
function fixphases!(phases, phasing, fids; refit=refitzero, keep=Int[], prompt=false, kw...)
    ok = findall(!isnothing, phases)
    if isempty(ok)
        @warn "No experiment could be phased automatically; pass phase= to set the phases"
        return fill((0.0, 0.0), length(phases)), fill(:none, length(phases))
    end
    med, outliers = p1outliers([phases[k][2] for k in ok])
    for k in setdiff(ok[outliers], keep)
        p1 = phases[k][2]
        p0 = refit(fids[k], med; kw...)
        if isnothing(p0)
            @warn "The first-order phase of experiment $k, $(round(p1; digits=1))°, is far " *
                  "from the series median of $(round(med; digits=1))°, but its zero-order " *
                  "phase could not be fitted again, so it was left as it was"
            continue
        end
        @info "The first-order phase of experiment $k, $(round(p1; digits=1))°, is far " *
              "from the series median of $(round(med; digits=1))°, so it was set to the " *
              "median and the zero-order phase fitted again"
        phases[k] = (p0, med)
        phasing[k] = :refit
    end
    for k in findall(isnothing, phases)
        p0 = refit(fids[k], med; snr=5, kw...)
        isnothing(p0) && continue
        @info "Experiment $k could not be phased automatically, so its zero-order phase " *
              "was fitted with the first-order phase fixed at the series median"
        phases[k] = (p0, med)
        phasing[k] = :refit
    end
    # outliers are repaired before any phase is borrowed, so none is borrowed from one
    fitted = findall(!isnothing, phases)
    centre, outliers = p0outliers([phases[k][1] for k in fitted])
    good = setdiff(fitted, fitted[outliers])
    for k in setdiff(fitted[outliers], keep)
        p0 = neighbourphase(phases, good, k)
        found = round(phases[k][1]; digits=1)
        far = "The zero-order phase of experiment $k, $(found)°, is far from the rest of " *
              "the series, around $(round(centre; digits=1))°"
        if askchoice("$far. If this spectrum is inverted, keep its phase.",
                     ["Use its neighbours' zero-order phase, $(round(p0; digits=1))°",
                      "Keep its own zero-order phase, $(found)°"]; prompt) == 2
            continue
        end
        prompt || @warn "$far, so it takes the zero-order phase of its neighbours, " *
                        "$(round(p0; digits=1))°. Pass phase= to choose them yourself"
        phases[k] = (p0, med)
        phasing[k] = :neighbours
    end
    for k in findall(isnothing, phases)
        p0 = neighbourphase(phases, good, k)
        @warn "Experiment $k could not be phased automatically, so it takes the zero-order " *
              "phase of its neighbours in the series, $(round(p0; digits=1))°"
        phases[k] = (p0, med)
        phasing[k] = :neighbours
    end
    return collect(NTuple{2,Float64}, phases), phasing
end

"The zero-order phase of `fid` fitted with the first-order phase fixed at `p1`, or `nothing`."
function refitzero(fid, p1; window, zerofill, solvent, snr=10)
    spec = autoprocess(fid; window, zerofill, solvent, phase=nothing, real=false)
    est = try
        estimatephase(spec, 1; order=0, p1, snr)
    catch err
        err isa NMRToolsError || rethrow()
        return nothing
    end
    return Float64(est.p0)
end

"""
The circular mean zero-order phase (degrees) of the nearest experiments either side of `k`
among those phased successfully, `ok`.
"""
function neighbourphase(phases, ok, k)
    near = filter(!isnothing, [findlast(<(k), ok), findfirst(>(k), ok)])
    p0 = [phases[ok[j]][1] for j in near]
    return rad2deg(atan(sum(sind, p0), sum(cosd, p0)))
end

"""
    p1outliers(p1) -> (median, indices)

The series median of the first-order phases `p1`, and the indices of those departing from it
by more than five robust standard deviations and by more than `P1TOLERANCE`. None for fewer
than three.
"""
function p1outliers(p1)
    med = median(p1)
    length(p1) < 3 && return med, Int[]
    tolerance = max(P1TOLERANCE, 5 * 1.4826 * median(abs.(p1 .- med)))
    return med, findall(x -> abs(x - med) > tolerance, p1)
end

"An angle in degrees wrapped into [-180, 180)."
wrap180(x) = mod(x + 180, 360) - 180

"""
    p0outliers(p0) -> (centre, indices)

The centre of the zero-order phases `p0` (degrees) and the indices of those departing from
it, round the circle, by more than five robust standard deviations and by more than
`P0TOLERANCE`. The centre is the circular mean moved to the median of the deviations from
it, so that a single wild phase barely shifts it. None for fewer than three.
"""
function p0outliers(p0)
    mean0 = rad2deg(atan(sum(sind, p0), sum(cosd, p0)))
    centre = mean0 + median(wrap180.(p0 .- mean0))
    length(p0) < 3 && return centre, Int[]
    deviation = abs.(wrap180.(p0 .- centre))
    tolerance = max(P0TOLERANCE, 5 * 1.4826 * median(deviation))
    return centre, findall(>(tolerance), deviation)
end

"FID `k` processed with exponential line broadening `lb` and its stored phases."
function spectrum(p::Processing, k, lb=p.lb[])
    return autoprocess(p.fids[k]; window=ExponentialWindow(lb), zerofill=p.zerofill,
                       solvent=p.solvent, phase=p.phases[k])
end

"The spectra from `p`, one or more planes per experiment."
SpectrumSeries(p::Processing) = SpectrumSeries([spectrum(p, k) for k in eachindex(p.fids)])

"Reprocess every experiment at line broadening `lb`, writing the planes into `s` in place."
function process!(s::SpectrumSeries, p::Processing, lb=p.lb[])
    for k in eachindex(p.fids)
        b = planesof(spectrum(p, k, lb))
        cols = planesfrom(s, k)
        s.intensities[:, cols] .= b.y
        s.noise[cols] .= b.noise
    end
    return s
end

source(p::Processing, k) = string(something(p.fids[k][:filename], ""))
