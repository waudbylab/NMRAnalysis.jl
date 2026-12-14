using NMRAnalysis
import NMRAnalysis: Exchange1D
import NMRAnalysis.Exchange1D:
                               NoExchangeModel, TwoStateModel, TwoStateBindingModel,
                               InducedFitModel,
                               R1Experiment, CESTExperiment, ExchangeProblem,
                               nstates, modelname, nmolecules,
                               exchangematrix, populations, defaultparams,
                               default_spin_params, default_nuisance_params,
                               field_label, liouvillian, liouvillian_inhom,
                               AbstractExperiment, AbstractModel,
                               simulate!, residuals, ratewres, nprofiledparams, fit,
                               R1rhoOnResExperiment, R1rhoOffResExperiment,
                               seriescoordinates, observable, coordinateunit,
                               parameterunit, experimenttype, resultstable, seriestable,
                               problemcomments, short_expt_path, _ParamItem,
                               _flatten_params_items, isatbound,
                               strongcorrelations, covariancematrixtable,
                               correlationmatrixtable,
                               correlationheatmap, exchangemodel, setparams!, paramindices,
                               resolvedcall, writepeaklist, integrationregion, FitResult
using NMRAnalysis: analysiscall, callstring
using CairoMakie
using ComponentArrays
using LinearAlgebra
using Measurements
using NMRTools: Power
using LinearAlgebra: tr
using Test

# Minimal experiment stand-in for tests that build a Liouvillian directly:
# liouvillian/liouvillian_inhom only reach for `field_teslas` (via field_label)
# and the base frequency, `spec[1, :bf]`.
#
# `bf` is in **Hz**: the Liouvillian forms an offset as Δδ · bf · 1e-6, so a value in MHz
# puts every state within a millihertz of resonance and any saturation field saturates the
# whole spectrum. It makes no difference to a test of what happens at equilibrium, and all
# the difference to a test of what happens off resonance.
struct StubSpec
    bf::Float64
end
Base.getindex(s::StubSpec, ::Int, ::Symbol) = s.bf

struct StubExperiment <: AbstractExperiment
    field_teslas::Float64
    spec::StubSpec
end

# Enough of an NMRData for `experimentdirectory`, which is all the output tables need of
# one: `spec[:filename]`.
struct FakeSpec
    filename::String
end
Base.getindex(s::FakeSpec, ::Symbol) = s.filename

"""A nominal calibration: one power level, the ideal power law, and an assumed B₁
inhomogeneity - what an experiment loaded without a calibration carries."""
function fakecalibration(ν1; inhomogeneity=0.05)
    return B1Calibration([Power(-12.0, :dB)], [ν1];
                         inhomogeneity)
end

"""A CEST experiment with plausible contents and no spectrum behind it."""
function fakecest(path="/data/set/101/pdata/1"; nu1=50.0, tsat=0.4, inhomogeneity=0.05)
    δsat = [-2.0, 0.0, 2.0]
    return CESTExperiment(FakeSpec(path), 14.1, Dict{String,Float64}(), δsat, nu1, tsat,
                          [1.0 ± 0.02, 0.6 ± 0.02, 0.95 ± 0.02], [0.99, 0.62, 0.94],
                          fakecalibration(nu1; inhomogeneity))
end

"""An on-resonance R1rho experiment, whose observable is a rate rather than an intensity,
and whose spin-lock field varies point by point."""
function fakeonres(path="/data/set/102/pdata/1"; inhomogeneity=0.05)
    return R1rhoOnResExperiment(FakeSpec(path), 14.1, Dict{String,Float64}(),
                                [12.0 ± 0.5, 9.0 ± 0.4], [12.2, 8.9],
                                [100.0, 500.0], [0.0, 0.04],
                                zeros(2, 2), 0.01,
                                fakecalibration(100.0; inhomogeneity))
end

"""An off-resonance R1rho experiment, whose spin-lock field is a single constant - the same
coordinate that varies point by point on resonance."""
function fakeoffres(path="/data/set/103/pdata/1"; inhomogeneity=0.05)
    return R1rhoOffResExperiment(FakeSpec(path), 14.1, Dict{String,Float64}(),
                                 [20.0 ± 0.8, 15.0 ± 0.6], [19.8, 15.2],
                                 [-1.0, 1.0], 250.0, [0.0, 0.04],
                                 zeros(2, 2), 0.01,
                                 fakecalibration(250.0; inhomogeneity))
end

"""A minimal fake experiment for exercising `fit`'s bookkeeping around
`nprofiledparams`, independent of any real NMR physics: `predicted = a * x` for a single
free spin parameter `a`, with an injected, arbitrary profiled-parameter count."""
struct DoFTestExperiment <: AbstractExperiment
    x::Vector{Float64}
    field_teslas::Float64
    observed_intensities::Vector{Measurement{Float64}}
    predicted_intensities::Vector{Float64}
    profiled::Int
end
default_spin_params(::DoFTestExperiment, nstates) = [:a => [1.0]]
default_nuisance_params(::DoFTestExperiment) = Pair{Symbol,Any}[]
function simulate!(expt::DoFTestExperiment, ::AbstractModel, params)
    expt.predicted_intensities .= params.spin.a[1] .* expt.x
    return nothing
end
nprofiledparams(expt::DoFTestExperiment) = expt.profiled

@testset "Exchange1D output" begin
    @testset "Per-experiment hooks" begin
        cest = fakecest()
        @test short_expt_path(cest) == joinpath("set", "101")
        @test experimenttype(cest) == "CEST"
        @test observable(cest) == (:I, "")

        coords = Dict(seriescoordinates(cest))
        @test coords[:offset] == [-2.0, 0.0, 2.0]   # one per data point
        @test coords[:nu1] == 50.0                  # constant across the experiment
        @test coordinateunit(:offset) == "ppm"
        @test coordinateunit(:nu1) == "Hz"

        # an R1rho experiment observes a rate, so it must not be labelled as an intensity
        @test observable(fakeonres()) == (:R1rho, "s-1")
        @test experimenttype(fakeonres()) == "On-resonance R1ρ"
    end

    @testset "Parameter units" begin
        unitof(label, section) = parameterunit(_ParamItem(label, 1, 0.0, section))
        @test unitof("spin.delta[1]", "spin") == "ppm"
        @test unitof("spin.R2_14p1T[2]", "spin") == "s-1"
        @test unitof("spin.R1_14p1T[1]", "spin") == "s-1"
        @test unitof("model.kex", "model") == "s-1"
        @test unitof("model.logkoff", "model") == "s-1"        # log storage is invisible
        @test unitof("nuisance.CEST_14p1T_I0", "nuisance") == ""
        # Kd comes out in whatever units the sample metadata uses, so none is claimed
        @test unitof("model.logKd", "model") == ""
    end

    @testset "Output tables" begin
        prob = ExchangeProblem([fakecest(), fakeonres(), fakeoffres()], NoExchangeModel(),
                               (peakppm=8.2, noiseppm=-1.0, ppmwidth=0.5))

        header, rows = resultstable(prob)
        @test header[1:4] == ["label", "type", "field (T)", "points"]
        @test length(rows) == 3
        @test rows[1][1] == joinpath("set", "101")
        @test rows[1][2] == "CEST"
        @test rows[1][4] == "3"

        # nu_SL is a constant off-resonance but a whole list on-resonance, so the column
        # exists and the on-resonance row must decline to fill it rather than stringify a
        # vector into the middle of a CSV
        nuslcol = findfirst(==("nu_SL (Hz)"), header)
        @test !isnothing(nuslcol)
        @test rows[2][nuslcol] == "NA"
        @test rows[3][nuslcol] == "250.0"

        sheader, srows = seriestable(prob)
        @test sheader[1:2] == ["source", "label"]
        # two observables, so a column triple each and no row labelled with the other
        @test "I" in sheader && "R1rho (s-1)" in sheader
        @test "I_err" in sheader && "R1rho_err (s-1)" in sheader
        @test "I_fit" in sheader && "R1rho_fit (s-1)" in sheader
        @test length(srows) == 7                 # 3 CEST points plus 2 and 2 R1rho points
        icol = findfirst(==("I"), sheader)
        rcol = findfirst(==("R1rho (s-1)"), sheader)
        @test srows[1][icol] != "NA" && srows[1][rcol] == "NA"
        @test srows[end][icol] == "NA" && srows[end][rcol] != "NA"
        # every coordinate is filled in where it applies and NA where it does not
        offcol = findfirst(==("offset (ppm)"), sheader)
        @test srows[1][offcol] == "-2.0"         # CEST saturation offset
        @test srows[4][offcol] == "NA"           # on-resonance: no offset
        # no cell may contain a comma, or the row would not parse
        @test all(!occursin(",", cell) for row in srows for cell in row)

        comments = problemcomments(prob)
        @test any(occursin("NMRAnalysis.jl", c) for c in comments)
        @test any(occursin("Integration: peak 8.2 ppm", c) for c in comments)
        @test count(c -> startswith(c, "Source:"), comments) == 3
    end
end

@testset "Exchange1D" begin
    @testset "field_label" begin
        @test field_label(14.1) == Symbol("14p1T")
        @test field_label(23.49) == Symbol("23p49T")
        @test field_label(11.0) == Symbol("11p0T")
    end

    @testset "NoExchangeModel" begin
        model = NoExchangeModel()
        @test nstates(model) == 1
        @test modelname(model) == "No exchange"

        params = ComponentArray(; model=defaultparams(model))
        K = exchangematrix(model, params, Dict{String,Float64}())
        @test size(K) == (1, 1)
        @test K[1, 1] == 0.0

        p = populations(model, params, Dict{String,Float64}())
        @test p == [1.0]
    end

    @testset "TwoStateModel" begin
        model = TwoStateModel()
        @test nstates(model) == 2

        pB = 0.05
        dGB = log((1 - pB) / pB)  # ΔG reconstructing pB = 0.05
        params = ComponentArray(;
                                model=ComponentArray(; logkex=log(1000.0), dGB=dGB))
        K = exchangematrix(model, params, Dict{String,Float64}())
        @test size(K) == (2, 2)

        # column sums must be zero (conservation of magnetisation)
        @test sum(K; dims=1) ≈ zeros(1, 2) atol = 1e-10

        # off-diagonal rates
        @test K[2, 1] ≈ 1000.0 * 0.05   # kBA = kex * pB
        @test K[1, 2] ≈ 1000.0 * 0.95   # kAB = kex * pA

        p = populations(model, params, Dict{String,Float64}())
        @test sum(p) ≈ 1.0
        @test p[1] ≈ 0.95
        @test p[2] ≈ 0.05
    end

    @testset "TwoStateBindingModel" begin
        model = TwoStateBindingModel(Dict(:A => "protein", :X => "ligand"))
        @test nstates(model) == 2
        @test nmolecules(model) == 2

        @test defaultparams(model).logKd ≈ log(100.0)
        @test defaultparams(model).logkoff ≈ log(5000.0)
    end

    @testset "InducedFitModel" begin
        model = InducedFitModel(Dict(:A => "protein", :X => "ligand"))
        @test nstates(model) == 3
        @test nmolecules(model) == 2

        p0 = defaultparams(model)
        @test p0.logKd ≈ log(10.0)
        @test p0.logkoff ≈ log(1000.0)
        @test p0.logkclose ≈ log(1000.0)
        @test p0.logkopen ≈ log(10.0)

        A0, X0 = 50.0, 20.0
        expt = R1Experiment(nothing, 14.1, Dict("protein" => A0, "ligand" => X0),
                            [0.1], [1.0 ± 0.02], zeros(1), :exponential_decay)
        params = ComponentArray(; model=p0)

        p = populations(model, params, expt)
        @test sum(p) ≈ 1.0
        @test all(p .> 0)

        K = exchangematrix(model, params, expt)
        @test size(K) == (3, 3)
        @test K[1, 3] == 0.0 && K[3, 1] == 0.0  # no direct A <-> C exchange
        @test sum(K; dims=1) ≈ zeros(1, 3) atol = 1e-8  # conservation of magnetisation
        @test K * p ≈ zeros(3) atol = 1e-8  # populations are the stationary distribution

        # detailed balance across each edge of the (cycle-free) A-B-C chain
        koff = exp(params.model.logkoff)
        kclose = exp(params.model.logkclose)
        kopen = exp(params.model.logkopen)
        @test K[2, 1] * p[1] ≈ koff * p[2] atol = 1e-8      # kAB*pA = kBA*pB
        @test kclose * p[2] ≈ kopen * p[3] atol = 1e-8      # kBC*pB = kCB*pC

        # in the absence of ligand, everything is free
        exptnolig = R1Experiment(nothing, 14.1, Dict("protein" => A0, "ligand" => 0.0),
                                 [0.1], [1.0 ± 0.02], zeros(1), :exponential_decay)
        @test populations(model, params, exptnolig) ≈ [1.0, 0.0, 0.0] atol = 1e-8
    end

    # Note: most liouvillian tests require a real NMR experiment (spec with :bf metadata)
    # and cannot be tested with spec=nothing. These are tested via integration tests.
    # The stub below supplies just enough (field_teslas, spec[1, :bf]) to build a
    # Liouvillian directly.

    @testset "liouvillian_inhom - equilibrium is stationary" begin
        # The exchange block must be K ⊗ I₃, i.e. K[i,j] = rate from j to i, matching
        # the convention documented on exchangematrix (zero column sums). Building it
        # transposed leaves the diagonal untouched, so it is easy to miss: it shows up
        # as magnetisation that is not conserved.
        #
        # Physical invariant: with the saturation field off, magnetisation starting at
        # equilibrium (Mz = populations) must not evolve, so L * M₀ = 0.
        model = TwoStateModel()
        pB = 0.05
        params = ComponentArray(;
                                model=ComponentArray(; logkex=log(1000.0),
                                                     dGB=log((1 - pB) / pB)),
                                spin=ComponentArray(; delta=[0.0, 5.0],
                                                    R1_14p1T=[1.0], R2_14p1T=[10.0, 10.0]))
        expt = StubExperiment(14.1, StubSpec(564.0e6))

        p0 = populations(model, params, expt)
        N = nstates(model)
        M0 = zeros(3N + 1)
        for i in 1:N
            M0[3(i - 1) + 3] = p0[i]
        end
        M0[end] = 1.0

        # spinlock_hz = 0: no saturation, so equilibrium must be a fixed point
        L = liouvillian_inhom(model, params, expt, -100.0, 0.0)
        @test L * M0 ≈ zeros(3N + 1) atol = 1e-9

        # the exchange block itself must conserve magnetisation (zero column sums)
        # over the Mz rows, independent of relaxation/shift terms
        K = exchangematrix(model, params, expt)
        @test sum(K; dims=1) ≈ zeros(1, N) atol = 1e-10
        @test K * p0 ≈ zeros(N) atol = 1e-10

        # and the homogeneous Liouvillian must agree with it on the exchange block
        Lhom = liouvillian(model, params, expt, -100.0, 0.0)
        @test Lhom[1:(3N), 1:(3N)] ≈ L[1:(3N), 1:(3N)] atol = 1e-10
    end

    @testset "R1 simulate! - exponential decay" begin
        delays = [0.05, 0.1, 0.2, 0.5, 1.0, 2.0]
        observed = [1.0 ± 0.02, 0.9 ± 0.02, 0.8 ± 0.02,
                    0.6 ± 0.02, 0.4 ± 0.02, 0.2 ± 0.02]
        predicted = zeros(length(delays))
        expt = R1Experiment(nothing, 14.1, Dict{String,Float64}(), delays,
                            observed, predicted, :exponential_decay)

        model = NoExchangeModel()
        params = ComponentArray(; model=ComponentArray(),
                                spin=ComponentArray(; R2_14p1T=[15.0],
                                                    R1_14p1T=[2.0]),
                                nuisance=ComponentArray(;
                                                        R1_14p1T_I0=1.0))

        simulate!(expt, model, params)

        R1 = 2.0
        expected = 1.0 .* exp.(-delays .* R1)
        @test expt.predicted_intensities ≈ expected
    end

    @testset "R1 simulate! - inversion recovery" begin
        delays = [0.05, 0.1, 0.2, 0.5, 1.0, 2.0]
        observed = [-0.8 ± 0.02, -0.5 ± 0.02, 0.0 ± 0.02,
                    0.5 ± 0.02, 0.8 ± 0.02, 0.95 ± 0.02]
        predicted = zeros(length(delays))
        expt = R1Experiment(nothing, 14.1, Dict{String,Float64}(), delays,
                            observed, predicted, :inversion_recovery)

        model = NoExchangeModel()
        params = ComponentArray(; model=ComponentArray(),
                                spin=ComponentArray(; R2_14p1T=[15.0],
                                                    R1_14p1T=[2.0]),
                                nuisance=ComponentArray(; R1_14p1T_I0=1.0,
                                                        R1_14p1T_inv_factor=2.0))

        simulate!(expt, model, params)

        R1 = 2.0
        expected = 1.0 .* (1.0 .- 2.0 .* exp.(-delays .* R1))
        @test expt.predicted_intensities ≈ expected
    end

    @testset "Residuals" begin
        delays = [0.1, 0.2, 0.5]
        noise = 0.05
        observed = [0.8 ± noise, 0.6 ± noise, 0.3 ± noise]
        predicted = [0.82, 0.61, 0.28]
        expt = R1Experiment(nothing, 14.1, Dict{String,Float64}(), delays,
                            observed, predicted, :exponential_decay)

        r = residuals(expt)
        @test length(r) == 3
        @test r[1] ≈ (0.8 - 0.82) / noise
        @test r[2] ≈ (0.6 - 0.61) / noise
        @test r[3] ≈ (0.3 - 0.28) / noise
    end

    @testset "R1rho residuals - I0 eliminated by variable projection" begin
        TSL = [0.0, 0.05, 0.1, 0.2]
        νSL = [100.0, 500.0]
        R_true = [15.0, 8.0]
        I0_true = [1.0, 0.8]  # a different amplitude per condition
        rawintensities = hcat([I0_true[k] .* exp.(-TSL .* R_true[k])
                               for k in eachindex(νSL)]...)
        noise = 0.01

        expt = R1rhoOnResExperiment(FakeSpec("dummy"), 14.1, Dict{String,Float64}(),
                                    zeros(2) .± 1.0, copy(R_true), νSL, TSL,
                                    rawintensities, noise, fakecalibration(νSL[1]))

        # predicted_intensities (set here as if simulate! had just run) already holds
        # the true rate for each condition, so the analytically-eliminated I0 exactly
        # reproduces the noiseless data and every residual vanishes
        r = residuals(expt)
        @test length(r) == length(TSL) * length(νSL)
        @test all(abs.(r) .< 1e-8)

        # a rate that doesn't match the data leaves a nonzero residual: I0 elimination
        # cannot also absorb an error in the (nonlinear) rate itself
        expt.predicted_intensities .= R_true .+ 5.0
        @test any(abs.(residuals(expt)) .> 1e-3)

        offresexpt = R1rhoOffResExperiment(FakeSpec("dummy"), 14.1, Dict{String,Float64}(),
                                           zeros(2) .± 1.0, copy(R_true), νSL, 300.0, TSL,
                                           rawintensities, noise,
                                           fakecalibration(300.0))
        @test all(abs.(residuals(offresexpt)) .< 1e-8)
    end

    @testset "R1rho decayfigure - exponential fits behind the rates" begin
        TSL = [0.0, 0.01, 0.02, 0.04, 0.08]
        R = [12.0, 9.0]
        raw = hcat([exp.(-TSL .* r) for r in R]...)
        on = R1rhoOnResExperiment(FakeSpec("dummy"), 14.1, Dict{String,Float64}(),
                                  R .± 0.5, copy(R), [100.0, 500.0], TSL, raw, 0.01,
                                  fakecalibration(100.0))
        off = R1rhoOffResExperiment(FakeSpec("dummy"), 14.1, Dict{String,Float64}(),
                                    R .± 0.5, copy(R), [-1.0, 1.0], 250.0, TSL, raw,
                                    0.01, fakecalibration(250.0))
        @test NMRAnalysis.Exchange1D.decayfigure(on) isa Figure
        @test NMRAnalysis.Exchange1D.decayfigure(off) isa Figure
        @test isnothing(NMRAnalysis.Exchange1D.decayfigure(fakecest()))
    end

    @testset "R1rho simulate! - tilt follows the fitted resonance" begin
        # A slowly exchanging minor state leaves the decay close to a single exponential,
        # at the slowest rate of the Liouvillian, wherever the spin-lock is applied. That
        # holds only if the projection axis is the effective field at the *fitted* major
        # state resonance (0.3 ppm), not at the centre of the spectrum.
        model = TwoStateModel()
        pB = 0.05
        params = ComponentArray(;
                                model=ComponentArray(; logkex=log(300.0),
                                                     dGB=log((1 - pB) / pB)),
                                spin=ComponentArray(; delta=[0.3, 1.3],
                                                    R1_14p1T=[1.0], R2_14p1T=[10.0, 10.0]),
                                nuisance=ComponentArray())
        offsets = [0.0, 0.8, 1.1]
        expt = R1rhoOffResExperiment(StubSpec(600e6), 14.1, Dict{String,Float64}(),
                                     zeros(3) .± 1.0, zeros(3), offsets, 200.0,
                                     [0.0, 0.01], zeros(2, 3), 0.01,
                                     fakecalibration(200.0; inhomogeneity=0.0))
        simulate!(expt, model, params)
        for (k, δ) in enumerate(offsets)
            L = liouvillian(model, params, expt, δ, 200.0)
            @test expt.predicted_intensities[k] ≈ -maximum(real, eigvals(L)) rtol = 0.01
        end
    end

    @testset "R1rho simulate! - binding model populations" begin
        model = TwoStateBindingModel(Dict(:A => "a", :X => "x"))
        params = ComponentArray(;
                                model=ComponentArray(; logKd=log(100.0),
                                                     logkoff=log(300.0)),
                                spin=ComponentArray(; delta=[0.0, 1.0],
                                                    R1_14p1T=[1.0], R2_14p1T=[10.0, 10.0]),
                                nuisance=ComponentArray())
        conc = Dict("a" => 1.0, "x" => 200.0)
        expt = R1rhoOnResExperiment(StubSpec(600e6), 14.1, conc, zeros(2) .± 1.0,
                                    zeros(2), [100.0, 500.0], [0.0, 0.01], zeros(2, 2),
                                    0.01, fakecalibration(100.0; inhomogeneity=0.0))
        simulate!(expt, model, params)
        @test all(isfinite, expt.predicted_intensities)
        @test all(expt.predicted_intensities .> 0)
    end

    @testset "R1rho ratewres - per-condition rate residual for display" begin
        expt = fakeonres()
        wr = ratewres(expt)
        yobs = expt.observed_intensities
        expected = (Measurements.value.(yobs) .- expt.predicted_intensities) ./
                   Measurements.uncertainty.(yobs)
        @test wr ≈ expected
    end

    @testset "nprofiledparams" begin
        # unprofiled experiment types don't override it
        expt = R1Experiment(nothing, 14.1, Dict{String,Float64}(), [0.1],
                            [1.0 ± 0.02], zeros(1), :exponential_decay)
        @test nprofiledparams(expt) == 0

        # one I0 profiled analytically per condition (see residuals above)
        @test nprofiledparams(fakeonres()) == 2   # two νSL conditions
        @test nprofiledparams(fakeoffres()) == 2  # two offsets
    end

    @testset "fit - profiled parameters inflate dof and rescale covariance" begin
        # predicted = a * x is exactly the same separable-amplitude shape as R1rho's I0, so
        # it stands in for a real R1rho fit without needing the Bloch-McConnell machinery:
        # nprofiledparams doesn't touch what curve_fit itself sees, only the bookkeeping fit
        # derives from it afterwards, so this isolates that bookkeeping from convergence
        # behaviour.
        x = collect(1.0:20.0)
        observed = (3.0 .* x .+ 0.1 .* sin.(x)) .± 1.0
        mkexpt(profiled) = DoFTestExperiment(x, 14.1, observed, zeros(length(x)), profiled)

        prob0 = ExchangeProblem([mkexpt(0)], NoExchangeModel())
        prob5 = ExchangeProblem([mkexpt(5)], NoExchangeModel())
        params0 = defaultparams(prob0)

        result0 = fit(prob0, params0)
        result5 = fit(prob5, params0)

        @test result0.nobs == 20
        @test result0.nparams == 1  # just `a` - no profiled parameters
        @test result0.dof == 19

        @test result5.nobs == 20
        @test result5.nparams == 1 + 5  # `a` plus 5 profiled amplitudes
        @test result5.dof == 20 - 6

        # nprofiledparams plays no part in what curve_fit optimises, so both fits land on
        # the same parameter estimate and the same chi2 - only the reported dof, reduced
        # chi2 and uncertainty should differ
        @test result0.params_value.spin.a[1] ≈ result5.params_value.spin.a[1]
        @test result0.chi2 ≈ result5.chi2

        @test result0.reduced_chi2 ≈ result0.chi2 / 19
        @test result5.reduced_chi2 ≈ result5.chi2 / 14

        # the covariance is the same curve_fit output rescaled onto the true dof
        scale = result0.dof / result5.dof
        @test result5.cov ≈ result0.cov .* scale
    end

    @testset "defaultparams - structure" begin
        expt = R1Experiment(nothing, 14.1, Dict{String,Float64}(),
                            [0.1, 0.2, 0.5],
                            [1.0 ± 0.02, 0.8 ± 0.02, 0.5 ± 0.02],
                            zeros(3), :exponential_decay)

        prob = ExchangeProblem([expt], TwoStateModel())
        params = defaultparams(prob)

        # model section
        @test haskey(params, :model)
        @test params.model.logkex ≈ log(1000.0)
        @test params.model.dGB ≈ log(0.95 / 0.05)

        # spin section — R1 experiments don't need delta (chemical shifts)
        @test haskey(params, :spin)
        @test !haskey(params.spin, :delta)

        fl = field_label(14.1)
        @test haskey(params.spin, Symbol("R1_", fl))
        @test length(params.spin[Symbol("R1_", fl)]) == 1  # scalar (shared across states)

        # nuisance section — flat keys like :R1_14p1T_I0
        @test haskey(params, :nuisance)
        @test haskey(params.nuisance, Symbol("R1_", fl, "_I0"))
        @test params.nuisance[Symbol("R1_", fl, "_I0")] == 1.0
    end

    @testset "defaultparams - inversion recovery" begin
        expt = R1Experiment(nothing, 14.1, Dict{String,Float64}(),
                            [0.1, 0.2, 0.5],
                            [1.0 ± 0.02, 0.8 ± 0.02, 0.5 ± 0.02],
                            zeros(3), :inversion_recovery)

        prob = ExchangeProblem([expt], NoExchangeModel())
        params = defaultparams(prob)

        fl = field_label(14.1)
        @test params.nuisance[Symbol("R1_", fl, "_I0")] == 1.0
        @test params.nuisance[Symbol("R1_", fl, "_inv_factor")] == 2.0
    end

    @testset "defaultparams - multiple fields" begin
        expt1 = R1Experiment(nothing, 14.1, Dict{String,Float64}(),
                             [0.1], [1.0 ± 0.02], zeros(1),
                             :exponential_decay)
        expt2 = R1Experiment(nothing, 18.79, Dict{String,Float64}(),
                             [0.1], [1.0 ± 0.02], zeros(1),
                             :exponential_decay)

        prob = ExchangeProblem([expt1, expt2], TwoStateModel())
        params = defaultparams(prob)

        fl1 = field_label(14.1)
        fl2 = field_label(18.79)
        @test haskey(params.spin, Symbol("R1_", fl1))
        @test haskey(params.spin, Symbol("R1_", fl2))

        # nuisance params for both fields
        @test haskey(params.nuisance, Symbol("R1_", fl1, "_I0"))
        @test haskey(params.nuisance, Symbol("R1_", fl2, "_I0"))
    end

    @testset "Problem simulate! and residuals" begin
        delays = [0.1, 0.2, 0.5, 1.0]
        R1_true = 2.0
        I0_true = 1.0
        true_intensities = I0_true .* exp.(-delays .* R1_true)
        noise = 0.02

        observed = true_intensities .± noise
        predicted = zeros(length(delays))
        expt = R1Experiment(nothing, 14.1, Dict{String,Float64}(), delays,
                            observed, predicted, :exponential_decay)

        prob = ExchangeProblem([expt], NoExchangeModel())

        params = ComponentArray(; model=ComponentArray(),
                                spin=ComponentArray(; R2_14p1T=[15.0],
                                                    R1_14p1T=[R1_true]),
                                nuisance=ComponentArray(;
                                                        R1_14p1T_I0=I0_true))

        # simulate should fill predicted_intensities
        simulate!(prob, params)
        @test expt.predicted_intensities ≈ true_intensities

        # residuals should be near zero when predicted matches observed
        r = residuals(prob, params)
        @test all(abs.(r) .< 1e-10)
    end
end

@testset "Automatic dispatch" begin
    # The dispatcher works on classified filenames, so this needs no data: a folder holding
    # a CEST experiment and the nutation calibrations recorded beside it should offer one
    # exchange analysis over all of them, the calibrations included.
    File(name, types, features) = NMRAnalysis.AnalysisDispatch.ExperimentFile(name, types,
                                                                              features)
    cest = File("101", ["1d", "cest"], String[])
    calib = [File("10", ["1d", "calibration"], ["nutation"]),
             File("11", ["1d", "calibration"], ["nutation"])]

    matched = Exchange1D.exchangeexperiments([cest; calib])
    @test Set(e.filename for e in matched) == Set(["101", "10", "11"])
    # and the calibrations are the calibration, not data to fit
    @test Exchange1D.iscalibration(calib[1])
    @test !Exchange1D.iscalibration(cest)

    # a calibration on its own is not an exchange analysis
    @test Exchange1D.exchangeexperiments(calib) === nothing
    # nor is an on-resonance R1ρ experiment, which joins a fit without triggering one
    @test Exchange1D.exchangeexperiments([File("102", ["1d", "r1rho"],
                                               ["on_resonance"])]) === nothing

    # the dispatcher offers it, over every one of those files
    options = NMRAnalysis.AnalysisDispatch.find_available_analyses([cest; calib])
    exchange = only(filter(o -> startswith(o.rule.name, "Exchange"), options))
    @test Set(e.filename for e in exchange.matched_files) == Set(["101", "10", "11"])
end

@testset "B₁ inhomogeneity in the simulations" begin
    # A two-state system, and parameters built by hand (as the Liouvillian tests do) so
    # that the simulation under test is the only thing being exercised.
    model = TwoStateModel()
    pB = 0.05
    params = ComponentArray(;
                            model=ComponentArray(; logkex=log(1000.0),
                                                 dGB=log((1 - pB) / pB)),
                            spin=ComponentArray(; delta=[0.0, 5.0],
                                                R1_14p1T=[1.0], R2_14p1T=[10.0, 10.0]),
                            nuisance=ComponentArray(; CEST_14p1T_I0=1.0))
    ν1, Tsat = 50.0, 0.4
    δsat = [-2.0, 0.0, 2.0, 5.0]

    bf = 564.0e6      # Hz - see the note on `StubSpec`
    cestexpt(inhom) = CESTExperiment(StubSpec(bf), 14.1, Dict{String,Float64}(), δsat,
                                     ν1, Tsat, [1.0 ± 0.02 for _ in δsat],
                                     zeros(length(δsat)),
                                     B1Calibration([Power(-12.0, :dB)], [ν1];
                                                   inhomogeneity=inhom))

    # equilibrium magnetisation, augmented, as `simulate!` starts from
    function equilibrium(expt)
        N = nstates(model)
        p0 = populations(model, params, expt)
        M0 = zeros(3N + 1)
        for i in 1:N
            M0[3(i - 1) + 3] = p0[i]
        end
        M0[end] = 1.0
        return M0
    end

    mz(expt, δ, ν) = sum((exp(liouvillian_inhom(model, params, expt, δ, ν) * Tsat) * equilibrium(expt))[3:3:end])

    @testset "CEST averages the profile over the distribution" begin
        # With no inhomogeneity, one Liouvillian per offset, exactly as before.
        sharp = cestexpt(0.0)
        simulate!(sharp, model, params)
        @test sharp.predicted_intensities ≈ [mz(sharp, δ, ν1) for δ in δsat]

        # With a spread, the weighted sum of the profiles each part of the sample gives.
        # Mz is measured directly, so this weighted sum is what the spectrum reports.
        broad = cestexpt(0.05)
        simulate!(broad, model, params)
        d = B1Distribution(0.05)
        @test broad.predicted_intensities ≈
              [sum(w * mz(broad, δ, s * ν1) for (s, w) in zip(d.scaling, d.weight))
               for δ in δsat]
        @test broad.predicted_intensities != sharp.predicted_intensities
        # -2 ppm is 1128 Hz from the major state and 3948 Hz from the minor: a 50 Hz field
        # saturates neither, so the spread of that field cannot matter, and the
        # magnetisation is still at equilibrium
        @test broad.predicted_intensities[1] ≈ sharp.predicted_intensities[1] rtol = 1e-3
        # a 50 Hz field 1128 Hz off resonance still costs a fraction of a percent, so this
        # is one-sided rather than a tolerance guessed at
        @test sharp.predicted_intensities[1] > 0.95
        # on the minor state's shift it is saturated, and transfers to the major state
        @test sharp.predicted_intensities[end] < 0.95
    end

    @testset "R₁ρ averages the decay, not the rate" begin
        νSL, TSL = [100.0, 500.0], [0.0, 0.02, 0.04]
        onres(inhom) = R1rhoOnResExperiment(StubSpec(bf), 14.1, Dict{String,Float64}(),
                                            [12.0 ± 0.5, 9.0 ± 0.4], zeros(2), νSL, TSL,
                                            zeros(length(TSL), length(νSL)), 0.01,
                                            B1Calibration([Power(-12.0, :dB)], [νSL[1]];
                                                          inhomogeneity=inhom))

        sharp = onres(0.0)
        simulate!(sharp, model, params)
        # observable-projected mean lifetime, as `simulate!`: major-state magnetisation
        # along the tilt axis of a field ν, whose angle scales with ν / ν0
        p = populations(model, params, sharp)
        major = [1; zeros(length(p) - 1)]
        function rate(e, ν, ν0)
            L = liouvillian(model, params, e, params.spin.delta[1], ν)
            θ = (π / 2) * ν / ν0
            u = [sin(θ), 0, cos(θ)]
            return -dot(kron(major, u), kron(p, u)) / dot(kron(major, u), L \ kron(p, u))
        end
        @test sharp.predicted_intensities ≈ [rate(sharp, ν, ν) for ν in νSL]

        # The apparent rate of a monoexponential fit to a sum of exponentials lies below
        # the weighted mean of the rates - the point of `b1rate` - by a margin that grows
        # with the evolution time and the spread of rates.
        broad = onres(0.05)
        simulate!(broad, model, params)
        d = B1Distribution(0.05)
        meanrates = [b1average(ν -> rate(broad, ν, ν0), d, ν0) for ν0 in νSL]
        @test all(broad.predicted_intensities .< meanrates)
        @test broad.predicted_intensities ≈ meanrates rtol = 0.05
    end
end

@testset "Fit diagnostics" begin
    @testset "isatbound" begin
        @test isatbound(0.0, 0.0)              # exactly on the bound
        @test isatbound(1e-9, 0.0)             # within tolerance of the bound
        @test !isatbound(0.5, 0.0)             # well clear of the bound
        @test !isatbound(1.0, -Inf)            # no finite bound to sit on
    end

    @testset "strongcorrelations" begin
        cor = [1.0 0.97 0.1;
               0.97 1.0 0.99;
               0.1 0.99 1.0]
        pairs = strongcorrelations(cor)
        @test (1, 2, 0.97) in pairs
        @test (2, 3, 0.99) in pairs
        @test !any(p -> p[1] == 1 && p[2] == 3, pairs)
    end

    @testset "fit() reports cov, cor, freeidx and atbound" begin
        # data with no decay at all: the least-squares optimum is exactly R1 = 0,
        # I0 = 1, so a correctly box-constrained fit should drive R1 onto the lower
        # bound `_ratelowerbound` enforces for relaxation rates.
        delays = [0.1, 0.5, 1.0, 2.0, 4.0]
        observed = fill(1.0 ± 0.01, length(delays))
        expt = R1Experiment(nothing, 14.1, Dict{String,Float64}(), delays,
                            observed, zeros(length(delays)), :exponential_decay)
        prob = ExchangeProblem([expt], NoExchangeModel())
        p0 = defaultparams(prob)

        result = fit(prob, p0)

        n = result.nparams
        @test size(result.cov) == (n, n)
        @test size(result.cor) == (n, n)
        @test all(x -> x ≈ 1.0, diag(result.cor))
        @test result.cor ≈ transpose(result.cor)
        @test length(result.freeidx) == n
        @test issorted(result.freeidx)

        r1item = only(filter(i -> startswith(i.label, "spin.R1_"),
                             _flatten_params_items(result.params)))
        @test result.params_value.spin[Symbol("R1_", field_label(14.1))][1] < 1e-4
        @test r1item.flat_index in result.atbound
    end

    @testset "fit() with a fixed parameter shrinks freeidx" begin
        delays = [0.1, 0.5, 1.0, 2.0]
        R1_true = 2.0
        I0_true = 1.0
        observed = (I0_true .* exp.(-delays .* R1_true)) .± 0.01
        expt = R1Experiment(nothing, 14.1, Dict{String,Float64}(), delays,
                            observed, zeros(length(delays)), :exponential_decay)
        prob = ExchangeProblem([expt], NoExchangeModel())
        p0 = defaultparams(prob)

        i0tag = Symbol("R1_", field_label(14.1), "_I0")
        i0item = only(filter(i -> i.label == "nuisance.$i0tag", _flatten_params_items(p0)))
        result = fit(prob, p0; fixed=Set([i0item.flat_index]))

        @test result.nparams == length(p0) - 1
        @test i0item.flat_index ∉ result.freeidx
        @test size(result.cov) == (result.nparams, result.nparams)
        @test result.params.nuisance[i0tag] == I0_true ± 0.0  # fixed, so unchanged
    end

    @testset "covariancematrixtable / correlationmatrixtable" begin
        delays = [0.1, 0.2, 0.5, 1.0]
        R1_true = 2.0
        I0_true = 1.0
        observed = (I0_true .* exp.(-delays .* R1_true)) .± 0.01
        expt = R1Experiment(nothing, 14.1, Dict{String,Float64}(), delays,
                            observed, zeros(length(delays)), :exponential_decay)
        prob = ExchangeProblem([expt], NoExchangeModel())
        result = fit(prob, defaultparams(prob))

        covheader, covrows = covariancematrixtable(result)
        corheader, corrows = correlationmatrixtable(result)

        freelabels = [item.label
                      for item in _flatten_params_items(result.params)[result.freeidx]]
        @test covheader == corheader == vcat(["parameter"], freelabels)
        @test length(covrows) == length(corrows) == length(freelabels)
        @test all(row[1] == label for (row, label) in zip(covrows, freelabels))

        # correlation.csv's diagonal is always 1 (a parameter correlates perfectly with
        # itself); covariance.csv's diagonal is each parameter's variance
        n = length(freelabels)
        for i in 1:n
            @test parse(Float64, corrows[i][1 + i]) ≈ 1.0
            @test parse(Float64, covrows[i][1 + i]) ≈ result.cov[i, i]
        end
    end

    @testset "correlationheatmap" begin
        delays = [0.1, 0.2, 0.5, 1.0]
        observed = (1.0 .* exp.(-delays .* 2.0)) .± 0.01
        expt = R1Experiment(nothing, 14.1, Dict{String,Float64}(), delays,
                            observed, zeros(length(delays)), :exponential_decay)
        prob = ExchangeProblem([expt], NoExchangeModel())
        result = fit(prob, defaultparams(prob))

        @test correlationheatmap(result) isa Figure
    end

    @testset "The analysis record and keyword arguments" begin
        x = collect(1.0:20.0)
        observed = (3.0 .* x .+ 0.1 .* sin.(x)) .± 1.0
        prob = ExchangeProblem([DoFTestExperiment(x, 14.1, observed, zeros(length(x)), 0)],
                               NoExchangeModel())
        p0 = defaultparams(prob)
        label = only(_flatten_params_items(p0)).label

        # models are named by their type
        @test exchangemodel(:NoExchangeModel) isa NoExchangeModel
        @test exchangemodel("TwoStateModel") isa TwoStateModel
        @test exchangemodel(nothing) === nothing
        @test_throws ArgumentError exchangemodel(:NoSuchModel)

        # starting values and fixed parameters by label
        setparams!(p0, [label => 2.5])
        @test only(_flatten_params_items(p0)).value == 2.5
        @test paramindices(p0, [label]) == Set([1])
        @test_throws ArgumentError setparams!(p0, ["spin.nope" => 1.0])
        @test_throws ArgumentError paramindices(p0, ["spin.nope"])

        # the record holds everything the fit was set up with
        result = fit(prob, p0)
        call = analysiscall("exchange1d", ["11", "12"])
        text = callstring(resolvedcall(call, result))
        @test occursin("model=:NoExchangeModel", text)
        @test occursin("initial=[\"$label\" => 2.5]", text)
        @test !occursin("fixed=", text)
        fixedresult = FitResult((f == :fixed ? Set([1]) : getfield(result, f)
                                 for f in fieldnames(FitResult))...)
        @test occursin("fixed=[\"$label\"]", callstring(resolvedcall(call, fixedresult)))

        # the integration region, as the 1D peak list
        dir = mktempdir()
        prob.integration = (; peakppm=8.2, noiseppm=-1.0, ppmwidth=0.6)
        writepeaklist(joinpath(dir, "peaklist.csv"), prob)
        region = integrationregion(dir)
        @test region[1] ≈ 8.2 && region[2] ≈ -1.0 && region[3] ≈ 0.6
    end
end
