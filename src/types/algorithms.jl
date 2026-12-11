# Resolution algorithms -------------------------------------------------------------

"""
    Algorithm

Resolution algorithm, passed as third argument of [`solve`](@ref).
"""
abstract type Algorithm end

"""
    IR()

Iteratively Reweighted algorithm derived from the direct application of the first-order optimality condition (Aucejo & De Smet, JSV 2020; MSSP 2020). Algorithm of the additive and multiplicative formulations.
"""
struct IR <: Algorithm end

"""
    MAP()

Maximum a posteriori estimate of the hierarchical Bayesian model — optimal Bayesian regularization (Aucejo & De Smet, MSSP 2019). Default algorithm for [`Bayesian`](@ref) with `Lq` priors.
"""
struct MAP <: Algorithm end

"""
    ElementWise()

Element-wise Bayesian algorithm (Relevance Vector Regression), internal: the algorithm of [`Bayesian`](@ref) with an [`ARD`](@ref) prior, selected by [`default_algorithm`](@ref). Each component of `L u` has its own Gaussian prior precision, estimated jointly with `u` (sparse Bayesian learning).
"""
struct ElementWise <: Algorithm end

"""
    default_algorithm(formulation)

Algorithm used by `solve(prob, formulation)` when none is given.

**Inputs**
- `formulation` - `Formulation`: `Additive`, `Multiplicative` or `Bayesian`

**Outputs**
- `alg` - `Algorithm`: `IR()` for the additive and multiplicative formulations, `MAP()` for the Bayesian formulation with `Lq` priors, the element-wise algorithm (Relevance Vector Regression) with an `ARD` prior
"""
default_algorithm(::Additive) = IR()
default_algorithm(::Multiplicative) = IR()
default_algorithm(::Bayesian) = MAP()
default_algorithm(::Bayesian{<:ARDPrior}) = ElementWise()
