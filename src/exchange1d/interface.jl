# ═══════════════════════════════════════════════════════════════════════════
# Console styling
# ═══════════════════════════════════════════════════════════════════════════

"""Bold, cyan section heading for a stage of the interactive workflow —
consistent with the styling `FitResult`'s `show` method already uses for its
own section titles."""
sectionheader(msg::AbstractString) = printstyled(msg * "\n"; bold=true, color=:cyan)

"""A quieter status line for routine progress/confirmation messages (e.g.
per-file loading) that don't need `@info`'s logging prefix or full emphasis
— `@info`/`@warn` are reserved here for things that genuinely need to stand
out."""
detail(msg::AbstractString) = printstyled(msg * "\n"; color=:light_black)

"""
    exchange1d(filenames; calibration=nothing, model=nothing, molecules=nothing,
               concentrations=nothing, peaklist=nothing, initial=nothing, fixed=nothing,
               prompt=isinteractive())

Interactive text-based interface for 1D chemical exchange analysis.

Guides the user through:
1. Model selection
2. Molecule mapping (if required by model)
3. Peak integration parameters
4. Parameter review and editing
5. Fitting and display of results
6. Saving results

Each step is skipped where its keyword is given, so a saved analysis repeats without a
question asked: `reopen` passes every one of them, as they were when the fit was saved.

# Arguments
- `filenames`: Vector of paths to NMR experiment directories
- `calibration`: the B₁ field strengths and inhomogeneity to simulate with, as a
  [`B1Calibration`](@ref NMRAnalysis.B1Calibration) or as the nutation calibration experiment(s) to fit for one.
  Without it, each experiment's own reference pulse gives the field strengths on the
  assumption of a perfectly linear amplifier, and the B₁ inhomogeneity is taken to be 5%.
- `model`: the exchange model, by its type name (e.g. `:TwoStateModel`), or a model.
- `molecules`: for a model of several molecules, which sample molecule plays each role, as
  `role => name` pairs, e.g. `[:ligand => "Nbox", :protein => "FIR"]`.
- `concentrations`: concentrations to use where the sample metadata gives none, as
  `name => value` pairs.
- `peaklist`: the integration region and noise position, as a `peaklist.csv` (one region
  and a `noise` row) or a folder holding one.
- `initial`: starting values of the fitted parameters, as `label => value` pairs, with the
  labels and internal parametrisation of the saved `analysis.toml` (`model.logKd`, the
  logarithm of Kd).
- `fixed`: the labels of parameters held at their starting values.
- `prompt`: whether to ask for anything not given, and offer the parameter editor. Without
  it (the default outside an interactive session) the fit runs once and is returned,
  unsaved.

# Example
```julia
# spin-lock fields and B₁ inhomogeneity from a set of nutation calibrations
exchange1d(["cest/11", "r1rho/12"]; calibration=["cal/1", "cal/2", "cal/3"])
```
"""
function exchange1d(filenames::AbstractVector{<:AbstractString}; calibration=nothing,
                    model=nothing, molecules=nothing, concentrations=nothing,
                    peaklist=nothing, initial=nothing, fixed=nothing,
                    prompt::Bool=isinteractive())
    filenames = collect(String, filenames)
    call = analysiscall("exchange1d", filenames; calibration)
    println()
    sectionheader("Exchange 1D analysis")
    println()

    # ── 1. Model selection ──────────────────────────────────────────────
    model = @something(exchangemodel(model), _prompt_model(; prompt), return nothing)
    println()

    # ── 2. Build problem ────────────────────────────────────────────────
    prob = ExchangeProblem(filenames, model; calibration)
    println()
    sectionheader("Loaded $(length(prob.experiments)) experiments:")
    for expt in prob.experiments
        println("  $(short_expt_path(expt)) ($(typeof(expt).name.name), $(expt.field_teslas) T)")
    end
    println()
    reportcalibration(prob)

    # ── 3. Molecule mapping (if model requires it) ──────────────────────
    if nmolecules(model) > 1
        if isnothing(molecules)
            prompt || throw(ArgumentError("which sample molecule plays each role of " *
                                          "$(modelname(model)) is not given: pass molecules"))
            _prompt_moleculemap!(model, prob) || return nothing
        else
            foreach(((r, n),) -> model.moleculemap[Symbol(r)] = String(n), molecules)
        end
        isnothing(concentrations) ||
            foreach(((n, c),) -> model.concentrations[String(n)] = Float64(c),
                    concentrations)
        _prompt_concentrations!(model, prob; prompt)
        println()
    end

    # ── 4. Integration ──────────────────────────────────────────────────
    if isnothing(peaklist)
        prompt || throw(ArgumentError("no integration region given: pass peaklist"))
        _prompt_integration!(prob)
    else
        integrate!(prob, integrationregion(peaklist)...)
    end
    println()

    # ── 5. Parameters + fit loop ────────────────────────────────────────
    p0 = defaultparams(prob)
    isnothing(initial) || setparams!(p0, initial)
    fixedset = isnothing(fixed) ? Set{Int}() : paramindices(p0, fixed)
    while true
        if prompt
            p0 = _prompt_params(p0, prob, fixedset)
            p0 === nothing && return nothing
            println()
        end
        sectionheader("Fitting...")
        result = try
            fit(prob, p0; fixed=fixedset)
        catch err
            err isa InterruptException && rethrow()
            prompt || rethrow()
            fitfailure(err)
            continue  # back to edit the initial parameters
        end
        display(result)
        prompt || return result

        GLMakie.activate!()
        display(combineplots(result))

        action = _prompt_after_fit()
        if action == :save
            _save_results(result, call)
            return result
        elseif action == :adjust
            println()
            continue  # loop back to edit p0 (the initial parameters)
        else  # :quit
            return result
        end
    end
end

"""Explain a failed fit, so the initial parameters can be adjusted and the fit tried again."""
function fitfailure(err)
    @warn "The fit failed: $(sprint(showerror, err))"
    println("The simulation or fit could not be completed from these starting values. ",
            "This usually means that some initial parameter is far from sensible (a ",
            "rate, population or chemical shift that is extremely large or small), ",
            "so that the exchange matrix contains non-finite values. Adjust the ",
            "initial parameters and try again, or fix the parameters you know.")
    println()
    return nothing
end

"""The exchange model named by `model`: one already made, or one of its type name."""
exchangemodel(::Nothing) = nothing
exchangemodel(model::AbstractModel) = model
function exchangemodel(name::Union{Symbol,AbstractString})
    for T in _available_models()
        nameof(T) == Symbol(name) && return T()
    end
    return throw(ArgumentError("no exchange model called $name: choose from " *
                               join(nameof.(_available_models()), ", ")))
end

"""The `(peakppm, noiseppm, ppmwidth)` of the one region and the noise in a peak list."""
function integrationregion(peaklist)
    regs, noise = readpeaklist(peaklist)
    length(regs) == 1 ||
        throw(ArgumentError("exchange1d integrates one region, but the peak list has " *
                            "$(length(regs))"))
    isnothing(noise) && throw(ArgumentError("the peak list has no noise row"))
    r = only(regs)
    return (centre(r), noise, width(r))
end

"""Set the parameters named by `label => value` pairs, in their stored parametrisation."""
function setparams!(p0::ComponentArray, values)
    items = Dict(item.label => item for item in _flatten_params_items(p0))
    for (label, value) in values
        haskey(items, label) ||
            throw(ArgumentError("no parameter $label: the parameters are " *
                                join(keys(items), ", ")))
        _set_param!(p0, items[label].flat_index, Float64(value))
    end
    return p0
end

"""The flat indices of the parameters with the given labels."""
function paramindices(p0::ComponentArray, labels)
    items = Dict(item.label => item for item in _flatten_params_items(p0))
    for label in labels
        haskey(items, label) || throw(ArgumentError("no parameter $label to fix"))
    end
    return Set{Int}(items[label].flat_index for label in labels)
end

"""
    resolvedcall(call, result) -> AnalysisCall

The call that repeats a fit without a question: the one made, with the model, molecule
mapping, fallback concentrations, starting values and fixed parameters that `result` was
fitted with added. The integration region is saved as the folder's `peaklist.csv`.
"""
function resolvedcall(call::AnalysisCall, result::FitResult)
    m = result.prob.model
    items = _flatten_params_items(result.params0)
    extra = Pair{Symbol,Any}[:model => nameof(typeof(m))]
    if nmolecules(m) > 1
        push!(extra,
              :molecules => [role => m.moleculemap[role] for (role, _) in molecules(m)])
        isempty(m.concentrations) ||
            push!(extra,
                  :concentrations =>
                      [n => c for (n, c) in sort!(collect(m.concentrations))])
    end
    push!(extra, :initial => [item.label => Float64(item.value) for item in items])
    isempty(result.fixed) ||
        push!(extra,
              :fixed => [item.label for item in items if item.flat_index in result.fixed])
    return AnalysisCall(call.func, call.args, [call.kwargs; extra], call.dir)
end

function exchange1d(directory::String=""; kwargs...)
    filenames = select_expts(directory)
    isempty(filenames) && return nothing
    return exchange1d(filenames; kwargs...)
end

function exchange1d(exptno::Integer; kwargs...)
    return exchange1d(string(exptno); kwargs...)
end

function exchange1d(exptnos::AbstractVector{<:Integer}; kwargs...)
    return exchange1d(string.(exptnos); kwargs...)
end

"""
    reportcalibration(prob)

Print the B₁ calibration each experiment will be simulated with, so an assumed 5%
inhomogeneity is visible rather than silent. The keyword is easy to miss, so the analysis
says what it is using either way.
"""
function reportcalibration(prob::ExchangeProblem)
    cals = [expt.calibration
            for expt in prob.experiments if hasproperty(expt, :calibration)]
    isempty(cals) && return nothing
    sectionheader("B₁ calibration:")
    for cal in unique(cals)
        println("  ", cal)
    end
    any(cal -> npoints(cal) == 1, cals) &&
        detail("  Pass calibration=[\"folder\", …] to measure the field strengths and " *
               "the B₁ inhomogeneity from nutation experiments.")
    println()
    return nothing
end

# ═══════════════════════════════════════════════════════════════════════════
# Helper: experiment paths for display and reproducibility
# ═══════════════════════════════════════════════════════════════════════════

"""
    experimentdirectory(expt::AbstractExperiment) -> String

Full experiment directory (the parent of the `pdata/N` folder `spec[:filename]`
points into) — i.e. the path that was, or could be, passed to `exchange1d`.
"""
experimentdirectory(expt::AbstractExperiment) = dirname(dirname(expt.spec[:filename]))

"""Short `parent/number` form of `experimentdirectory(expt)`, for display."""
function short_expt_path(expt::AbstractExperiment)
    expt_dir = experimentdirectory(expt)
    parent_folder = basename(dirname(expt_dir))
    folder_num = basename(expt_dir)
    return joinpath(parent_folder, folder_num)
end

# ═══════════════════════════════════════════════════════════════════════════
# Step 1: Model selection
# ═══════════════════════════════════════════════════════════════════════════

function _available_models()
    models = Type[]
    _collect_concrete_subtypes!(AbstractModel, models)
    return models
end

function _collect_concrete_subtypes!(T, out)
    for S in subtypes(T)
        if isabstracttype(S)
            _collect_concrete_subtypes!(S, out)
        else
            push!(out, S)
        end
    end
end

function _prompt_model(; prompt::Bool=true)
    prompt || throw(ArgumentError("no exchange model given: pass model, one of " *
                                  join(nameof.(_available_models()), ", ")))
    model_types = _available_models()
    instances = sort!([T() for T in model_types]; by=modelorder)
    names = [modelname(m) for m in instances]
    push!(names, "Cancel")

    menu = RadioMenu(names)
    choice = request("Select exchange model:", menu)
    (choice == -1 || choice == length(names)) && return nothing

    model = instances[choice]
    detail("Selected model: $(modelname(model))")
    return model
end

# ═══════════════════════════════════════════════════════════════════════════
# Step 3: Molecule mapping
# ═══════════════════════════════════════════════════════════════════════════

function _prompt_moleculemap!(model, prob::ExchangeProblem)
    roles = molecules(model)

    # collect all unique sample molecule names, and the concentration(s) at
    # which each appears, across experiments
    all_names = String[]
    concentrations = Dict{String,Vector{Float64}}()
    for expt in prob.experiments
        for (name, conc) in sampleconcentrations(expt)
            name in all_names || push!(all_names, name)
            push!(get!(() -> Float64[], concentrations, name), conc)
        end
    end
    sort!(all_names)

    if isempty(all_names)
        detail("No sample concentration metadata found in any experiment — " *
               "enter a name and concentration for each molecule directly.")
        return _prompt_moleculemap_manual!(model, prob, roles)
    end

    println()
    sectionheader("Sample molecules:")
    for name in all_names
        println("  $name: $(_format_concrange(concentrations[name]))")
    end
    println()

    for (role, description) in roles
        options = copy(all_names)
        push!(options, "Cancel")
        menu = RadioMenu(options)
        choice = request("Assign :$role ($description) to:", menu)
        (choice == -1 || choice == length(options)) && return false
        model.moleculemap[role] = all_names[choice]
        detail("  :$role → $(all_names[choice])")
    end
    return true
end

"""
    _prompt_moleculemap_manual!(model, prob, roles) -> Bool

Fallback used by `_prompt_moleculemap!` when no experiment carries sample
concentration metadata: since there is no list of molecule names to pick
from, ask directly for a name and concentration for each role and populate
both `model.moleculemap` and `model.concentrations`.
"""
function _prompt_moleculemap_manual!(model, prob::ExchangeProblem, roles)
    for (role, description) in roles
        print("Name for :$role ($description): ")
        name = strip(readline())
        isempty(name) && return false
        model.moleculemap[role] = name

        conc = _prompt_value("Concentration of $name", nothing) do v
            return v > 0 || error("Concentration must be positive")
        end
        model.concentrations[name] = conc
        detail("  :$role → \"$name\" ($conc)")
    end
    return true
end

"""
    _prompt_concentrations!(model, prob::ExchangeProblem)

For each molecule role required by `model`, check whether every experiment
carries sample concentration metadata for it. If some (or all) experiments
lack it — e.g. because they weren't matched to a sample containing this
molecule — prompt the user for a fallback concentration value and store it in
`model.concentrations`, which `moleculeconcentration` (and hence
`modelconcentrations`) falls back to for experiments missing metadata.

Warning about a partial mismatch here, rather than only about a total one,
is what turns a `KeyError` buried deep in the fit (see issue #36) into an
actionable prompt at setup time.
"""
function _prompt_concentrations!(model, prob::ExchangeProblem; prompt::Bool=true)
    for (role, description) in molecules(model)
        name = model.moleculemap[role]
        haskey(model.concentrations, name) && continue

        unmatched = filter(expt -> !haskey(sampleconcentrations(expt), name),
                           prob.experiments)
        isempty(unmatched) && continue

        if length(unmatched) < length(prob.experiments)
            paths = join(short_expt_path.(unmatched), "\n  ")
            @warn "\"$name\" ($description) is missing sample concentration metadata in " *
                  "$(length(unmatched))/$(length(prob.experiments)) experiments — they are " *
                  "not matched to a sample containing \"$name\":\n  $paths\n" *
                  "Enter a fallback concentration to use for these experiments."
        else
            detail("No sample concentration found for \"$name\" ($description)")
        end
        prompt || throw(ArgumentError("no concentration for \"$name\" ($description): " *
                                      "pass concentrations"))
        conc = _prompt_value("Concentration of $name", nothing) do v
            return v > 0 || error("Concentration must be positive")
        end
        model.concentrations[name] = conc
    end
    return nothing
end

# ═══════════════════════════════════════════════════════════════════════════
# Step 4: Integration
# ═══════════════════════════════════════════════════════════════════════════

function _prompt_integration!(prob::ExchangeProblem)
    first_expt = prob.experiments[1]
    spec = first_expt.spec
    ppm_axis = dims(spec, F1Dim)
    ppm_min = round(minimum(ppm_axis); digits=2)
    ppm_max = round(maximum(ppm_axis); digits=2)
    default_peak = round(spec[1, :offsetppm]; digits=2)

    detail("Spectral range: $ppm_min to $ppm_max ppm")
    detail("Select the integration and noise regions in the window, then press Accept.")

    # One region serves every experiment in the problem, so overlay them all in the picker.
    peakppm, noiseppm, ppmwidth = pickregion([e.spec for e in prob.experiments];
                                             peakppm=default_peak)

    detail("Integrating: peak=$peakppm ppm, noise=$noiseppm ppm, width=$ppmwidth ppm")
    return integrate!(prob, peakppm, noiseppm, ppmwidth)
end

"""Prompt for a Float64 value with optional default and validation. Retries on error."""
function _prompt_value(validate::Function, prompt::String, default)
    while true
        if default === nothing
            print("$prompt: ")
        else
            print("$prompt [$default]: ")
        end
        input = strip(readline())
        value = if isempty(input) && default !== nothing
            default
        else
            tryparse(Float64, input)
        end
        if value === nothing
            @warn "Invalid number"
            continue
        end
        try
            validate(value)
            return value
        catch e
            @warn e.msg
        end
    end
end

# ═══════════════════════════════════════════════════════════════════════════
# Step 5: Parameter editing
# ═══════════════════════════════════════════════════════════════════════════

"""
    _prompt_params(p0, prob, fixed) -> ComponentArray or nothing

Interactive parameter editor. Returns edited parameters, or nothing if cancelled.

`fixed` is a `Set{Int}` of flat parameter indices (mutated in place) that are
held constant during fitting. Enter `fix` when editing a parameter to add it
to this set (freezing it at its current value), or `free` to remove it.

Parameters stored internally in log space (see `_islogparam`) are displayed
and entered here in linear space.
"""
function _prompt_params(p0::ComponentArray, prob::ExchangeProblem, fixed::Set{Int})
    state_labels = states(prob.model)
    fields = _unique_fields(prob.experiments)

    sectionheader("Parameter editor")
    println("  - select a parameter to view or edit its value")
    println("  - type 'fix' instead of a value to freeze it at its current value (excluded from fitting)")
    println("  - type 'free' to unfreeze a parameter previously fixed")
    println("  - press Enter with no input to leave it unchanged")
    println()

    while true
        items = _flatten_params_items(p0)
        labels = [_pretty_label(item, state_labels, fields) for item in items]
        maxlen = maximum(length, labels)
        menu_items = ["▶ Continue to fit"]
        append!(menu_items,
                [rpad(label, maxlen + 2) * "= " *
                 _format_value(_displayvalue(item, p0)) *
                 (item.flat_index in fixed ? "  [fixed]" : "")
                 for (label, item) in zip(labels, items)])
        push!(menu_items, "✕ Cancel")

        menu = RadioMenu(menu_items)
        choice = request("Review parameters (select to edit, 'fix'/'free' to lock, or continue):",
                         menu)
        println()

        # cancel
        (choice == -1 || choice == length(menu_items)) && return nothing
        # continue
        choice == 1 && break

        item = items[choice - 1]
        label = labels[choice - 1]
        statustag = item.flat_index in fixed ? " [fixed]" : ""
        print("  New value for $(label)$statustag [$(_format_value(_displayvalue(item, p0)))] " *
              "(or 'fix'/'free'): ")
        input = strip(readline())
        if isempty(input)
            # keep current value and fixed status
        elseif lowercase(input) in ("fix", "fixed")
            push!(fixed, item.flat_index)
        elseif lowercase(input) in ("free", "unfix", "unfixed")
            delete!(fixed, item.flat_index)
        else
            newval = tryparse(Float64, input)
            if newval === nothing
                @warn "Could not parse value: $input"
            elseif _islogparam(item)
                if newval <= 0
                    @warn "Value must be positive: $input"
                else
                    _set_param!(p0, item.flat_index, log(newval))
                end
            elseif _isdgparam(item)
                if !(0 < newval < 1)
                    @warn "Population must be between 0 and 1: $input"
                else
                    newdg = _dgvalue_for_population(p0.model, _paramkey(item), newval)
                    _set_param!(p0, item.flat_index, newdg)
                end
            else
                _set_param!(p0, item.flat_index, newval)
            end
        end
    end
    return p0
end

"""
A flattened parameter item: individual scalar elements, with array elements expanded.
- `label`: internal name (e.g. "spin.delta[1]")
- `flat_index`: index into the underlying flat data array of the ComponentArray
- `value`: the scalar value
- `section`: top-level section name (e.g. "model", "spin", "nuisance")
"""
struct _ParamItem
    label::String
    flat_index::Int
    value::Any
    section::String
end

"""Flatten a ComponentArray into individual scalar items, expanding arrays."""
function _flatten_params_items(ca::ComponentArray, prefix="", section="";
                               flat_offset::Ref{Int}=Ref(0))
    items = _ParamItem[]
    for key in keys(ca)
        val = ca[key]
        full = isempty(prefix) ? string(key) : prefix * "." * string(key)
        sec = isempty(section) ? string(key) : section
        if val isa ComponentArray
            append!(items, _flatten_params_items(val, full, sec; flat_offset))
        elseif val isa AbstractVector
            for i in eachindex(val)
                flat_offset[] += 1
                push!(items, _ParamItem(full * "[$i]", flat_offset[], val[i], sec))
            end
        else
            flat_offset[] += 1
            push!(items, _ParamItem(full, flat_offset[], val, sec))
        end
    end
    return items
end

"""Set a single scalar parameter by flat index into the underlying data."""
function _set_param!(ca::ComponentArray, flat_index::Int, value)
    getdata(ca)[flat_index] = value
    return ca
end

"""
    _islogparam(item::_ParamItem) -> Bool

Whether a parameter is stored internally as its natural logarithm. By
convention this is signalled by a `log` prefix on the parameter name (e.g.
`model.logKd`, `model.logkoff`) — any positive-only parameter can be
switched to log-space storage (to keep it from going negative during
fitting) simply by naming it this way in `defaultparams`/
`default_spin_params`/`default_nuisance_params` and exponentiating it where
it's used. Users always see and enter the linear (exponentiated) value —
the internal representation is invisible to them either way.
"""
function _islogparam(item::_ParamItem)
    return startswith(String(_paramkey(item)), "log")
end

"""Raw ComponentArray key for an item, i.e. its label with the section prefix
(and any trailing `[i]` array index) stripped."""
function _paramkey(item::_ParamItem)
    name = item.label
    prefix = item.section * "."
    if startswith(name, prefix)
        name = name[(length(prefix) + 1):end]
    end
    m = match(r"\[(\d+)\]$", name)
    m !== nothing && (name = name[1:(m.offset - 1)])
    return Symbol(name)
end

"""
    _isdgparam(item::_ParamItem) -> Bool

Whether a parameter follows the `dG<X>` convention (`model.dGB`, `model.dGC`,
...): an internal, unconstrained free energy difference (relative to a
reference state, e.g. `dGB = G_B - G_A`) standing in for a population
fraction. Unlike `_islogparam`, the user-facing value (`pB`, `pC`, ...) is
not a function of this one parameter alone — it also depends on the
*other* `dG*` values currently stored in the same `model` section, since
the underlying population fractions must sum to 1 (see `_dgpopulation` /
`_dgvalue_for_population`).
"""
function _isdgparam(item::_ParamItem)
    item.section == "model" || return false
    return match(r"^dG[A-Z]$", String(_paramkey(item))) !== nothing
end

"""`dG<X>` keys (e.g. `:dGB`, `:dGC`) present in a model parameter section."""
function _dgkeys(pmodel::ComponentArray)
    return [k for k in keys(pmodel)
            if match(r"^dG[A-Z]$", String(k)) !== nothing]
end

"""
    _dgpopulation(pmodel::ComponentArray, key::Symbol)

Population fraction for `key` (e.g. `:dGB` → `pB`), reconstructed from all
`dG*` values currently stored in `pmodel` (the model parameter section),
using the same reparametrization as `TwoStateModel`/`ThreeStateModel`'s
`populations` (population of the implicit reference state, e.g. A, is
`1 / (1 + Σ exp(-dG))`).
"""
function _dgpopulation(pmodel::ComponentArray, key::Symbol)
    denom = 1 + sum(exp(-pmodel[k]) for k in _dgkeys(pmodel))
    return exp(-pmodel[key]) / denom
end

"""
    _dgvalue_for_population(pmodel::ComponentArray, key::Symbol, pnew)

Inverse of `_dgpopulation`: the `dG` value for `key` that reproduces the
population fraction `pnew`, holding all *other* `dG*` values in `pmodel`
fixed at their current values.
"""
function _dgvalue_for_population(pmodel::ComponentArray, key::Symbol, pnew)
    Sother = sum(k == key ? 0.0 : exp(-pmodel[k]) for k in _dgkeys(pmodel))
    return -log(pnew * (1 + Sother) / (1 - pnew))
end

"""Convert a parameter item's stored value to linear (display/entry) space.
`params` is the enclosing top-level ComponentArray (with `.model`/`.spin`/
`.nuisance` sections), needed to reconstruct `dG`-parametrized populations."""
function _displayvalue(item::_ParamItem, params::ComponentArray)
    _islogparam(item) && return exp(item.value)
    _isdgparam(item) && return _dgpopulation(params.model, _paramkey(item))
    return item.value
end

# ═══════════════════════════════════════════════════════════════════════════
# Pretty parameter labels
# ═══════════════════════════════════════════════════════════════════════════

const _PARAM_DISPLAY_NAMES = Dict("delta" => "δ",
                                  "R2" => "R₂",
                                  "R1" => "R₁",
                                  "kex" => "kex",
                                  "koffB" => "koff,B",
                                  "koffC" => "koff,C",
                                  "koff" => "koff",
                                  "Kd" => "Kd",
                                  "R1_I0" => "I₀ (R₁)",
                                  "R1_inv_factor" => "Inversion factor (R₁)",
                                  "CEST_I0" => "I₀ (CEST)")

const _SECTION_TITLES = Dict("model" => "Exchange parameters",
                             "spin" => "Spin parameters",
                             "nuisance" => "Nuisance parameters")

"""Collect unique magnetic field strengths from experiments."""
function _unique_fields(experiments)
    fields = Float64[]
    for expt in experiments
        expt.field_teslas ∉ fields && push!(fields, expt.field_teslas)
    end
    return sort!(fields)
end

"""Format a field strength for display, e.g. 22.31 → \"22.31 T\"."""
function _format_field(field_teslas::Float64)
    s = string(round(field_teslas; digits=2))
    s = rstrip(rstrip(s, '0'), '.')
    return s * " T"
end

"""
    _format_concrange(values::Vector{Float64}) -> String

Format the concentration(s) at which a molecule appears across experiments:
a single value if consistent, otherwise the range observed (which usually
signals a titration series or inconsistently-entered sample metadata).
"""
function _format_concrange(values::Vector{Float64})
    lo, hi = extrema(values)
    return lo == hi ? string(lo) : "$lo to $hi (varies across experiments)"
end

"""
    _pretty_label(item, state_labels, unique_fields) -> String

Convert an internal parameter label like `spin.R2_22p31T[1]` to a
human-readable label like `R₂ (A)` or `R₂ (A) [22.31 T]`.
"""
function _pretty_label(item::_ParamItem, state_labels::Vector{String},
                       unique_fields::Vector{Float64})
    # strip section prefix
    name = item.label
    prefix = item.section * "."
    if startswith(name, prefix)
        name = name[(length(prefix) + 1):end]
    end

    # strip log marker — displayed/entered in linear space regardless of
    # internal storage, so the label should read the same either way
    startswith(name, "log") && (name = name[4:end])

    # extract array index
    state_idx = nothing
    m = match(r"\[(\d+)\]$", name)
    if m !== nothing
        state_idx = parse(Int, m[1])
        name = name[1:(m.offset - 1)]
    end

    # strip field label (e.g. _22p31T)
    show_field = length(unique_fields) > 1
    field_val = nothing
    for f in unique_fields
        fl = string(field_label(f))
        if occursin(fl, name)
            name = replace(name, fl => "")
            name = replace(name, "__" => "_")
            name = strip(name, '_')
            field_val = f
            break
        end
    end

    # map to display name — dG<X> (e.g. dGB) is a population reparametrized
    # for fitting (see `_isdgparam`) but is shown/entered as p<X> (e.g. pB)
    dgmatch = match(r"^dG([A-Z])$", name)
    pretty = if dgmatch !== nothing
        "p" * dgmatch[1]
    else
        get(_PARAM_DISPLAY_NAMES, name, name)
    end

    # add state label
    if state_idx !== nothing
        if state_idx <= length(state_labels)
            pretty *= " ($(state_labels[state_idx]))"
        else
            pretty *= " [$state_idx]"
        end
    end

    # add field if multiple fields present
    if show_field && field_val !== nothing
        pretty *= " [$(_format_field(field_val))]"
    end

    return pretty
end

"""Format a value for display — handles Measurement and plain numbers."""
_format_value(v::Measurement) = string(v)
_format_value(v::Float64) = string(v)
_format_value(v) = string(v)

# ═══════════════════════════════════════════════════════════════════════════
# Step 6: Plotting + post-fit prompt
# ═══════════════════════════════════════════════════════════════════════════

"""Prompt user after fit: save, adjust parameters, or quit."""
function _prompt_after_fit()
    menu = RadioMenu(["Save results", "Adjust parameters and refit", "Quit without saving"])
    choice = request("What next?", menu)
    if choice == 1
        return :save
    elseif choice == 2
        return :adjust
    else
        return :quit
    end
end

# ═══════════════════════════════════════════════════════════════════════════
# Step 7: Save results
# ═══════════════════════════════════════════════════════════════════════════

function _save_results(result::FitResult, call=nothing)
    default = NMRAnalysis.outputfolder()
    print("Save results to folder [$default]: ")
    input = strip(readline())
    outputfolder = isempty(input) ? default : input
    prepare_outputfolder(outputfolder)
    mkpath(joinpath(outputfolder, "experiments"))
    saved = String[]

    # every experiment on one grid
    save(joinpath(outputfolder, "fit.pdf"), combineplots(result); backend=CairoMakie)
    push!(saved, "fit.pdf")

    # one plot per experiment, sharing its basename with that experiment's CSV so the data
    # behind a plot sits beside it
    for (expt, p) in zip(result.prob.experiments, plotresults(result))
        name = safename(short_expt_path(expt))
        save(joinpath(outputfolder, "experiments", "$name.pdf"), p; backend=CairoMakie)
        push!(saved, joinpath("experiments", "$name.pdf"))
    end

    # the exponential fits behind an R₁ρ experiment's rates, beside that experiment's plot
    for expt in result.prob.experiments
        f = decayfigure(expt)
        isnothing(f) && continue
        name = safename(short_expt_path(expt))
        save(joinpath(outputfolder, "experiments", "$(name)_decays.pdf"), f;
             backend=CairoMakie)
        push!(saved, joinpath("experiments", "$(name)_decays.pdf"))
    end

    # Overlays of comparable experiments span several of them, so - like a cluster plot in
    # the 2D interface - they have no single experiment's data to sit beside and stay at
    # the top level under a prefixed name.
    overlays = overlayplots(result)
    for (i, p) in enumerate(overlays)
        save(joinpath(outputfolder, "overlay_$i.pdf"), p; backend=CairoMakie)
        push!(saved, "overlay_$i.pdf")
    end

    if result.nparams > 1
        save(joinpath(outputfolder, "correlation.pdf"), correlationheatmap(result);
             backend=CairoMakie)
        push!(saved, "correlation.pdf")
    end

    writepeaklist(joinpath(outputfolder, "peaklist.csv"), result.prob)
    writeresults!(result, outputfolder)
    append!(saved, ["peaklist.csv", "results.csv", "series.csv", "global.csv"])
    # the summary records the call with the peak list written above, so it comes after it
    writesummary(joinpath(outputfolder, "summary.txt"), result,
                 isnothing(call) ? nothing : resolvedcall(call, result))
    push!(saved, "summary.txt", RECORD)
    result.nparams > 1 && append!(saved, ["covariance.csv", "correlation.csv"])
    for expt in result.prob.experiments
        push!(saved, joinpath("experiments", "$(safename(short_expt_path(expt))).csv"))
    end

    # A B₁ calibration fitted for this fit is part of its record, so it is saved here
    # rather than when it was measured: inside this folder, and only once there is a
    # folder to put it in.
    if !isnothing(result.prob.savecalibration)
        result.prob.savecalibration(joinpath(outputfolder, "calibration"))
        push!(saved, joinpath("calibration", "*"))
    end

    println()
    sectionheader("Saved to $outputfolder:")
    for name in saved
        println("  $name")
    end
    println()

    return nothing
end

"""
    writeexperimentsummary(io::IO, prob::ExchangeProblem)

Write a plain-text summary of the experiments underlying `prob`: the model,
its molecule-to-sample mapping (if any), and — for each experiment — its
source filename, key acquisition parameters (via `experimentinfo`), and
sample concentrations. Saved alongside fit results by `_save_results` so an
analysis can always be traced back to its source data (issue #37).
"""
function writeexperimentsummary(io::IO, prob::ExchangeProblem)
    model = prob.model
    println(io, "Exchange 1D — experiment summary")
    println(io, "Model: $(modelname(model))")
    println(io)

    if nmolecules(model) > 1
        println(io, "Molecule mapping:")
        for (role, description) in molecules(model)
            name = model.moleculemap[role]
            fallback = get(model.concentrations, name, nothing)
            suffix = fallback === nothing ? "" : " (fallback concentration: $fallback)"
            println(io, "  :$role ($description) -> \"$name\"$suffix")
        end
        println(io)
    end

    if prob.integration !== nothing
        println(io, "Integration parameters:")
        println(io, "  Peak position: $(prob.integration.peakppm) ppm")
        println(io, "  Noise position: $(prob.integration.noiseppm) ppm")
        println(io, "  Integration width: $(prob.integration.ppmwidth) ppm")
        println(io)
    end

    for (i, expt) in enumerate(prob.experiments)
        println(io, "Experiment $i: $(short_expt_path(expt))")
        println(io, "  File: $(expt.spec[:filename])")
        for (key, value) in experimentinfo(expt)
            println(io, "  $key: $value")
        end
        sc = sampleconcentrations(expt)
        if !isempty(sc)
            println(io, "  Sample concentrations:")
            for name in sort!(collect(keys(sc)))
                println(io, "    $name: $(sc[name])")
            end
        end
        println(io)
    end
    return nothing
end
