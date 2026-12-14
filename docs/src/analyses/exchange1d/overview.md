# 1D Exchange Analysis

The Exchange1D module in NMRAnalysis.jl provides tools for analysing chemical exchange processes using 1D NMR experiments. It performs joint fitting of CEST (Chemical Exchange Saturation Transfer), on- and off-resonance R1ρ relaxation dispersion, and R1 relaxation data using Bloch-McConnell equations to extract exchange kinetics, populations, and chemical shift differences.

This page covers how to launch an analysis and what to expect from the interactive workflow. For the exchange models themselves — what each one represents physically and which parameters it exposes — see [Exchange Models](models.md). For the underlying Bloch-McConnell and simulation equations, see [Theory and Calculation Methods](theory.md).

!!! note "Relationship to `r1rho()`"
    This is a different tool from the standalone [`r1rho()`](../r1rho.md) GUI. `r1rho()` fits
    on-resonance R1ρ dispersion data alone, with its own dedicated interactive interface.
    `exchange1d()` instead performs joint Bloch-McConnell fitting across any combination of
    CEST, R1, and on-/off-resonance R1ρ experiments against a shared exchange model, through
    a text-based workflow rather than a GUI. Use `r1rho()` for routine on-resonance dispersion
    measurements; use `exchange1d()` when you need to combine multiple experiment types, or
    both resonance offsets, in a single global fit.

## Launching Exchange Analysis

### Via automatic dispatch

If your experiments have appropriate annotations, the `analyse()` function will detect a CEST or off-resonance R1ρ experiment (any accompanying R1 or on-resonance R1ρ experiments are included automatically) and offer exchange analysis. Any nutation calibration experiments in the selection are included too, and are used as the [B₁ calibration](../1d/calibration.md) rather than fitted as data:

```julia
using NMRAnalysis
analyse(["data/101", "data/102", "data/103"])

# with the nutation calibrations recorded beside them
analyse(["data/10", "data/11", "data/101", "data/102", "data/103"])
```

See [Automatic Analysis](../analyse.md) for details on how dispatch works.

### Direct launch with a directory

Call `exchange1d()` with a folder path to select experiments interactively:

```julia
exchange1d("data/exchange_expts")
```

### Direct launch with specific files

Provide experiment paths directly:

```julia
exchange1d(["data/101", "data/102", "data/103", "data/104"])
```

### Direct launch with a file dialog

Call with no arguments to open a file selection dialog:

```julia
exchange1d()
```

### With a B₁ calibration

The spin-lock and saturation field strengths, and the B₁ inhomogeneity the simulations
average over, can come from a nutation calibration rather than from the nominal power law:

```julia
# fit the calibration experiments as part of loading
exchange1d(["101", "102"]; calibration=["1", "2", "3"])

# or check the fits first, then reuse the calibration
cal = B1Calibration(calibration1d(["1", "2", "3"]))
exchange1d(["101", "102"]; calibration=cal)
```

Without it, each experiment's own reference pulse (`p1`/`pl1`) gives the field strengths on
the assumption of a perfectly linear amplifier, and the B₁ inhomogeneity is assumed to be
5%. Either way the analysis prints the calibration it is using before fitting, and records
it alongside the saved results. See [Pulse Calibration](../1d/calibration.md) for measuring
one and [B₁ Inhomogeneity](theory.md#B₁-Inhomogeneity) for how it enters the simulations.

## Supported Experiment Types

Exchange1D currently supports four experiment types, which can be combined in a joint fit:

| Experiment | Annotation type | Annotation feature | Description |
|---|---|---|---|
| **CEST** | `"cest"` | — | Saturation transfer profiles at varying offsets |
| **R1ρ (on-resonance)** | `"r1rho"` | `"on_resonance"` | Relaxation dispersion vs spin-lock field strength, spin-lock applied on-resonance |
| **R1ρ (off-resonance)** | `"r1rho"` | `"off_resonance"` | Relaxation dispersion vs saturation offset, at a fixed spin-lock field strength |
| **R1 relaxation** | `"relaxation"` | `"R1"` | Longitudinal relaxation decay or inversion-recovery |

When using automatic dispatch via `analyse()`, at least one CEST or off-resonance R1ρ
experiment must be present to offer exchange analysis; on-resonance R1ρ and R1 experiments
can be included in the joint fit but do not by themselves trigger it. Calling `exchange1d()`
directly accepts any combination of the four experiment types above; R1 experiments are
always optional and help constrain the longitudinal relaxation rate during fitting.

## Analysis Workflow

The interactive text-based workflow proceeds through the following steps:

### 1. Model selection

A menu is presented listing all available exchange models. Select the model appropriate for
your system — see [Exchange Models](models.md) for what each one represents and when to use it.

### 2. Experiment loading

Each input file is loaded and classified automatically based on its annotations. The loaded experiments are listed with their type and magnetic field strength.

### 3. Molecule mapping (binding models only)

For models involving multiple molecules (e.g. two-state binding), you are prompted to assign molecule roles (observed species, titrant) to the sample components found in the experiment metadata.

### 4. Peak integration

You pick the integration region and a signal-free noise position in a window showing every
experiment. All experiments are integrated at these positions. Noise is estimated from the standard deviation of the noise region across the variable dimension (e.g. saturation offsets for CEST, delays for R1).

### 5. Parameter review and fitting

Default parameters are assembled from the model and experiments. An interactive editor lets you review and modify initial values before fitting. After fitting, results are displayed as a table and diagnostic plots.

You can then choose to:
- **Save** the results to a folder
- **Adjust** parameters and refit
- **Quit** without saving

### 6. Saving results

If you choose to save, you are prompted for an output folder (`out` unless you type
another), which is written in the [standard layout](../../advanced/conventions.md):

```
out/
  summary.txt         the parameter tables, the fit statistics, and where every experiment came from
  analysis.toml       the analysis, with everything it was set up with: reopen("out") repeats it
  peaklist.csv        the integration region and the noise position
  results.csv         one row per experiment: its type, field, number of points and settings
  series.csv          the measurements, one row per experiment per data point
  global.csv          every fitted parameter, with its starting value, uncertainty and unit
  covariance.csv      covariance matrix of the fitted parameters (when more than one)
  correlation.csv     the same fit's correlation matrix
  correlation.pdf     correlation.csv as a heatmap
  fit.pdf             all experiments on one grid
  overlay_*.pdf       overlays of comparable experiments
  experiments/
    <experiment>.pdf  one plot per experiment
    <experiment>.csv  the data behind it, under the same name
    <experiment>_decays.pdf  R₁ρ experiments only: the exponential fit to each decay
```

A joint fit has no per-experiment results: every parameter is shared, whether across the
whole problem (the exchange parameters), across one field (the chemical shifts and
relaxation rates), or across one experiment type at one field (the nuisance parameters). So
`global.csv` is where the results of the fit are, and `results.csv` is an index of what went
into it.

Experiments observing different quantities get a column pair each in `series.csv`: a CEST or
R1 experiment contributes `I`, and an R1ρ experiment contributes `R1rho (s-1)`, since what it
observes is a relaxation rate already fitted from its own decay. A row carries `NA` in the
columns that do not apply to it.

!!! note "Concentration units"
    Concentrations come from the sample metadata, and any dissociation constant fitted from
    them is in whatever units that metadata uses. `global.csv` therefore leaves the unit of
    `Kd` blank rather than guessing at one.

!!! note "Correlated and bound-limited parameters"
    A joint fit with more than one free parameter reports a warning, both on screen and in
    the parameter tables, whenever two fitted parameters correlate at `|r| ≥ 0.95` — a sign
    they are trading off against each other rather than independently constrained by the
    data. The full correlation matrix behind that warning is in `correlation.csv` and
    `correlation.pdf`. A parameter tagged `(at bound)` (a relaxation rate pinned at zero, for
    instance) has converged onto a limit rather than an interior optimum, so its uncertainty
    describes how well-constrained that limit is, not a two-sided confidence interval.

### Repeating an analysis

Every step above is skipped where you give its answer as a keyword, so an analysis can be
run from a script, or repeated without a question:

```julia
exchange1d(["101", "102", "103"];
           model=:TwoStateBindingModel,
           molecules=[:ligand => "Nbox", :protein => "FIR"],
           peaklist="out")           # the integration region saved by an earlier fit
```

| Keyword | Answers |
|---|---|
| `model` | the exchange model, by its type name |
| `molecules` | which sample molecule plays each role, as `role => name` pairs |
| `concentrations` | concentrations where the sample metadata gives none, as `name => value` pairs |
| `peaklist` | the integration region and noise position: a `peaklist.csv`, or a folder holding one |
| `initial` | starting values, as `label => value` pairs, with the labels `analysis.toml` uses |
| `fixed` | the labels of parameters held at their starting values |

Saving records all of these in `analysis.toml`, as they were for the fit, so
`reopen("out")` repeats the fit exactly. Outside an interactive session, or with
`prompt=false`, nothing is asked: the fit runs once with what is given, and is returned
without being saved.

## Parameter Structure

Parameters are organised into three sections using a `ComponentArray`:

| Section | Contents | Example keys |
|---|---|---|
| **model** | Exchange kinetics and populations (see [Exchange Models](models.md)) | `logkex`, `dGB`, `logKd`, `logkoff` |
| **spin** | Chemical shifts and field-dependent relaxation rates | `delta`, `R2_14p1T`, `R1_14p1T` |
| **nuisance** | Per-experiment amplitude and correction factors | `R1_14p1T_I0`, `R1_14p1T_inv_factor` |

Field-dependent parameters are tagged with the magnetic field strength (e.g. `R2_14p1T` for 14.1 T). When experiments at multiple fields are combined, separate parameters are created for each field.

Chemical shifts (`delta`) and transverse relaxation rates (`R2`) are vectors with one value per state. Longitudinal relaxation (`R1`) is shared across states (length 1).

!!! note "Scripting against the fit"
    `exchange1d()` also returns a `FitResult` object, for scripted analyses that need
    programmatic access to the fitted parameters, uncertainties, and fit statistics rather
    than (or in addition to) the saved files above. See the `FitResult` entry in the
    [Exchange1D API reference](../../api/exchange1d.md) for its fields.

## Automatic dispatch

When exchange analysis is available (at least one CEST or off-resonance R1ρ experiment is present), it appears in the `analyse()` menu as "Exchange analysis (CEST / R1rho)". See [Automatic Analysis](../analyse.md) for how dispatch works in general, and [Analysis Rules](../../advanced/analysis_rules.md) for how to register custom analysis routines.
