struct TriangleBindingModel <: AbstractModel
    moleculemap::Dict{Symbol,String}
    concentrations::Dict{String,Float64}
end
function TriangleBindingModel()
    return TriangleBindingModel(Dict{Symbol,String}(), Dict{String,Float64}())
end
function TriangleBindingModel(moleculemap::Dict{Symbol,String})
    return TriangleBindingModel(moleculemap, Dict{String,Float64}())
end

modelname(::TriangleBindingModel) = "Triangular binding (Kd1, koff1, Kd2, koff2, kex)"
modelorder(::TriangleBindingModel) = 6
nstates(::TriangleBindingModel) = 3
states(::TriangleBindingModel) = ["free", "bound1", "bound2"]
nmolecules(::TriangleBindingModel) = 2
molecules(::TriangleBindingModel) = Dict(:A => "observed", :X => "titrant")
function defaultparams(::TriangleBindingModel)
    return ComponentArray(; logKd1=log(100.0), logkoff1=log(1000.0),
                          logKd2=log(500.0), logkoff2=log(5000.0),
                          logkex=log(1000.0))
end

"""
    populations(model::TriangleBindingModel, params, expt)

Calculate equilibrium populations for three-state triangular binding:

    A + L ⇌ B  (Kd1, koff1)
    A + L ⇌ C  (Kd2, koff2)
        B ⇌ C  (kex = kbc + kcb)

Direct B ⇌ C exchange obeys detailed balance, with K = [C]/[B] = Kd1/Kd2, so the
populations are identical to those for parallel binding and do not depend on `kex`.

Free ligand concentration is solved analytically from the quadratic binding
equation for two parallel binding sites (n1 = n2 = 1).
"""
function populations(model::TriangleBindingModel, params, expt)
    Kd1 = exp(params.model.logKd1)
    koff1 = exp(params.model.logkoff1)
    Kd2 = exp(params.model.logKd2)
    koff2 = exp(params.model.logkoff2)

    A0, X0 = modelconcentrations(model, expt)

    # Free ligand from quadratic solution (n1=n2=1, parallel sites)
    # From TITAN bmGeneralThreeStateParallel
    Lfree = real((Kd2*(X0 - A0) + Kd1*(X0 - (Kd2 + A0)) +
                  sqrt(4*Kd1*Kd2*(Kd1 + Kd2)*A0 +
                       (Kd1*X0 + Kd2*X0 + Kd1*Kd2 - (Kd1 + Kd2)*A0)^2)) /
                 (2*(Kd1 + Kd2)))

    kon1 = koff1 / Kd1
    kon2 = koff2 / Kd2
    kab = kon1 * Lfree
    kba = koff1
    kac = kon2 * Lfree
    kca = koff2

    denom = kba*kca + kca*kab + kba*kac
    pA = kba*kca / denom
    pB = kca*kab / denom
    pC = kba*kac / denom

    return [pA, pB, pC]
end

"""
    exchangematrix(model::TriangleBindingModel, params, expt)

Build the 3×3 exchange matrix for three-state triangular binding, in which the two
bound states B and C exchange directly as well as through free A:

    A + L ⇌ B  (kab = kon1 [L], kba = koff1)
    A + L ⇌ C  (kac = kon2 [L], kca = koff2)
        B ⇌ C  (kbc, kcb)

The direct exchange rate `kex = kbc + kcb` is divided between the forward and
reverse rates so that detailed balance holds around the cycle:

    kbc = kex Kd1 / (Kd1 + Kd2),    kcb = kex Kd2 / (Kd1 + Kd2)

These depend only on the ratio of dissociation constants, not on concentrations, so
the matrix stays finite when no titrant is present. Columns sum to zero; element
(i, j) is the rate of transfer from state j to state i. Taking `kex → 0` recovers the
parallel binding model.
"""
function exchangematrix(model::TriangleBindingModel, params, expt)
    Kd1 = exp(params.model.logKd1)
    koff1 = exp(params.model.logkoff1)
    Kd2 = exp(params.model.logKd2)
    koff2 = exp(params.model.logkoff2)
    kex = exp(params.model.logkex)

    A0, X0 = modelconcentrations(model, expt)

    Lfree = real((Kd2*(X0 - A0) + Kd1*(X0 - (Kd2 + A0)) +
                  sqrt(4*Kd1*Kd2*(Kd1 + Kd2)*A0 +
                       (Kd1*X0 + Kd2*X0 + Kd1*Kd2 - (Kd1 + Kd2)*A0)^2)) /
                 (2*(Kd1 + Kd2)))

    kon1 = koff1 / Kd1
    kon2 = koff2 / Kd2
    kab = kon1 * Lfree
    kba = koff1
    kac = kon2 * Lfree
    kca = koff2
    kbc = kex * Kd1 / (Kd1 + Kd2)
    kcb = kex * Kd2 / (Kd1 + Kd2)

    return [-kab-kac kba kca;
            kab -kba-kbc kcb;
            kac kbc -kca-kcb]
end

"""
    modelconcentrations(model::TriangleBindingModel, expt) -> (A0, X0)

Look up total concentrations of the observed species and binding partner
from the experiment sample concentrations dict, using the model's `moleculemap`
to translate role symbols (:A, :X) to molecule names. Falls back to
`model.concentrations` (populated interactively) when sample metadata is
unavailable.
"""
function modelconcentrations(model::TriangleBindingModel, expt)
    A0 = moleculeconcentration(model, expt, :A)
    X0 = moleculeconcentration(model, expt, :X)
    return A0, X0
end
