# Formulations of the regularized problem ----------------------------------------

"""
    Formulation

How data fidelity and regularization are combined:
[`Additive`](@ref), [`Multiplicative`](@ref) or [`Bayesian`](@ref).
"""
abstract type Formulation end

# Additive ------------------------------------------------------------------------

"""
    Additive(prior; λ = LCurve())

Additive regularization

    û = argmin ‖y - Hu‖²_{R⁻¹} + Σ_g λ_g R_g(L_g u_g)

`Lq(2.0)` gives the Tikhonov regularization, `Lq(1.0)` the LASSO, [`Groups`](@ref) the group generalized Tikhonov regularization.

**Inputs**
- `prior` - `RegularizationTerm`: regularization term (`Lq`, `Lpq` or `Groups`)
- `λ` - `Real`, `AbstractVector{<:Real}` or `ParameterChoice`: fixed regularization   parameter, one parameter per group (multi-parameter regularization), or rule selecting it at each iteration (`LCurve()`, `GCV()`, `BayesEstimator()`)

**Outputs**
- `f` - `Additive`: formulation, to be passed to [`solve`](@ref)
"""
struct Additive{R<:RegularizationTerm, P} <: Formulation
    prior::R
    λ::P
end

function Additive(prior::RegularizationTerm; λ = LCurve())
    check_not_ard(prior)
    check_lambda(λ)
    return Additive(prior, λ)
end

# ARD priors only make sense in the Bayesian formulation
check_not_ard(prior) = has_ard(prior) &&
    throw(ArgumentError("ARD is a prior of the Bayesian formulation: use Bayesian(ARD(...))"))

check_lambda(::ParameterChoice) = nothing
check_lambda(rule::Union{Heuristic,LambdaMax}) =
    throw(ArgumentError("$(rule) is only an initialization rule (`init` keyword of `solve`)"))
check_lambda(λ::Real) = λ > 0 || throw(ArgumentError("λ must be positive"))
check_lambda(λ::AbstractVector{<:Real}) = all(>(0), λ) || throw(ArgumentError("λ must be positive"))

# Multiplicative ------------------------------------------------------------------

"""
Combination of local regularization terms in the multiplicative formulation.
"""
abstract type Coupling end
struct SumCoupling <: Coupling end      # ordinary multiplicative regularization
struct ProductCoupling <: Coupling end  # multi-parameter multiplicative regularization

"""
    Multiplicative(prior; multiparameter = false)

Multiplicative regularization — no regularization parameter to tune beforehand:

* ordinary multiplicative regularization (OMR): `û = argmin ‖y - Hu‖² · Σ_g R_g(L_g u_g)`
* multi-parameter multiplicative regularization (MPMR): `û = argmin ‖y - Hu‖² · Π_g R_g(L_g u_g)`, which yields one adaptive regularization parameter per group.

**Inputs**
- `prior` - `RegularizationTerm`: regularization term (`Lq`, `Lpq` or `Groups`)
- `multiparameter` - `Bool`: `false` for the OMR (default), `true` for the MPMR

**Outputs**
- `f` - `Multiplicative`: formulation, to be passed to [`solve`](@ref)
"""
struct Multiplicative{R<:RegularizationTerm, C<:Coupling} <: Formulation
    prior::R
end

function Multiplicative(prior::RegularizationTerm; multiparameter::Bool = false)
    check_not_ard(prior)
    return multiparameter ? Multiplicative{typeof(prior), ProductCoupling}(prior) :
                            Multiplicative{typeof(prior), SumCoupling}(prior)
end

# Bayesian ------------------------------------------------------------------------

"""
    Estimated()

Marks a hyperparameter of the [`Bayesian`](@ref) formulation as optimized jointly with the solution (MAP of its full conditional distribution).
"""
struct Estimated end

"""
    Fixed()

Keeps the shape parameters `q_g` of the [`Bayesian`](@ref) formulation at the values given in the prior (`Lq(q_g)`).
"""
struct Fixed end

"""
    Bayesian(prior; τn = default, τs = Estimated(), q = Estimated(), shape_bounds = (0.01, 2.0))

Hierarchical Bayesian formulation: normal likelihood of covariance `R/τn` (`R`: noise covariance given to [`solve`](@ref)) and, for each group, a generalized Gaussian prior on `L_g u_g` with shape `q_g` and precision `τs_g`:

    p(u, τn, τs, q | y) ∝ p(y | u, τn) Π_g p(L_g u_g | τs_g, q_g) p(τs_g) p(q_g) p(τn)

Each hyperparameter is either optimized (`Estimated()`) or fixed. Real and complex data lead to different distributions (real or circular complex normal and generalized Gaussian laws). Weakly informative Gamma hyperpriors are used for the estimated hyperparameters.

With an [`ARD`](@ref) prior, `Bayesian(ARD())`, the model has one Gaussian prior precision per component of `L u` instead (Relevance Vector Regression): the signal precisions are always estimated, and `q` and `shape_bounds` are not used.

**Inputs**
- `prior` - `RegularizationTerm`: `Lq` terms (possibly in `Groups`) giving the initial shapes `q_g` and the smoothing operators, or `ARD` terms (possibly in `Groups`, not mixed with `Lq` terms)
- `τn` - `Real` or `Estimated`: noise precision. `τn = 1` means that `R` is the exact noise covariance. By default, `τn = 1` when `R` is given to `solve`, estimated otherwise
- `τs` - `Estimated`, `Real` or `AbstractVector{<:Real}`: signal precisions (one value for  all groups or one per group); `Estimated()` only for an `ARD` prior
- `q` - `Estimated` or `Fixed`: shape parameters estimated, or kept at the values of `prior` (`Lq` terms)
- `shape_bounds` - `Tuple{Real,Real}`: search interval of the estimated shape parameters (`Lq` terms)

**Outputs**
- `f` - `Bayesian`: formulation, to be passed to [`solve`](@ref)
"""
struct Bayesian{R<:RegularizationTerm, N, S, Q<:Union{Estimated,Fixed}} <: Formulation
    prior::R
    τn::N
    τs::S
    q::Q
    shape_bounds::Tuple{Float64,Float64}
end

function Bayesian(prior::RegularizationTerm; τn = nothing, τs = Estimated(),
                  q::Union{Estimated,Fixed} = Estimated(), shape_bounds = (0.01, 2.0))
    τn isa AbstractVector && throw(ArgumentError("τn must be `Estimated()` or a positive number"))
    check_precision(τn)
    check_precision(τs)
    check_ard(prior, τs)
    lb, ub = shape_bounds
    0 < lb < ub || throw(ArgumentError("invalid shape bounds $shape_bounds"))
    return Bayesian(prior, τn, τs, q, (Float64(lb), Float64(ub)))
end

# An ARD prior is not mixed with other terms and estimates its element-wise precisions
function check_ard(prior, τs)
    has_ard(prior) || return nothing
    prior isa ARDPrior ||
        throw(ArgumentError("ARD terms cannot be mixed with other terms in Groups"))
    τs isa Estimated ||
        throw(ArgumentError("the ARD prior estimates its element-wise precisions: use τs = Estimated()"))
    return nothing
end

check_precision(::Estimated) = nothing
check_precision(::Nothing) = nothing   # τn: default, resolved by `solve` from R
check_precision(τ::Real) = τ > 0 || throw(ArgumentError("precision parameters must be positive"))
check_precision(τ::AbstractVector{<:Real}) =
    all(>(0), τ) || throw(ArgumentError("precision parameters must be positive"))
check_precision(τ) = throw(ArgumentError("a precision parameter must be `Estimated()` or a positive number, got $τ"))
