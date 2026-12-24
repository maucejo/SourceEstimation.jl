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

    û = argmin ½‖y - Hu‖²_{R⁻¹} + Σ_g (λ_g/q_g) R_g(L_g u_g)      (real data)
    û = argmin  ‖y - Hu‖²_{R⁻¹} + Σ_g  λ_g      R_g(L_g u_g)      (complex data)

where `R_g` is the norm `‖·‖_q^q` or `‖·‖_{p,q}^q` of the group and `q_g` its exponent `q`. With these conventions, `λ_g = τs_g / τn` is the ratio of the precisions of the prior and of the noise of the [`Bayesian`](@ref) formulation. The two problems are identical for `q_g = 2`; with real data and `q = 1`, `λ` is the usual parameter of the LASSO, `½‖y - Hu‖² + λ‖u‖₁`.

`Lq(2.0)` gives the Tikhonov regularization, `Lq(1.0)` the LASSO, [`Groups`](@ref) the group generalized Tikhonov regularization (Aucejo, JSV 2014).

**Inputs**
- `prior` - `RegularizationTerm`: regularization term (`Lq`, `Lpq` or `Groups`)
- `λ` - `Real`, `AbstractVector{<:Real}` or `ParameterChoice`: fixed regularization   parameter, one parameter per group (multi-parameter regularization), or rule selecting it at each iteration (`LCurve()`, `GCV()`, `BayesEstimator()`, `UCurve()`, `Reginska()`, `BayesianLCurve()`; `Discrepancy()`, `UPRE()` if the noise covariance `R` is given to [`solve`](@ref); `SCurve(level)`)

**Outputs**
- `f` - `Additive`: formulation, to be passed to [`solve`](@ref)

**Example**
```julia
sol = solve(prob, Additive(Lq(2.0)))             # λ chosen by the L-curve
sol = solve(prob, Additive(Lq(1.0); λ = 1e-3))   # fixed λ
G = Groups(1:10 => Lq(2.0), 11:30 => Lq(2.0))
sol = solve(prob, Additive(G; λ = [1e-3, 1e-1])) # one λ per group
```

**References**
- M. Aucejo. Structural source identification using a generalized Tikhonov regularization. *Journal of Sound and Vibration*, 333(22):5693–5707, 2014. [doi:10.1016/j.jsv.2014.06.027](https://doi.org/10.1016/j.jsv.2014.06.027)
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

Multiplicative regularization (Aucejo & De Smet, MSSP 2017, 2018) — no regularization parameter to tune beforehand:

* ordinary multiplicative regularization (OMR): `û = argmin ‖y - Hu‖² · Σ_g s_g R_g(L_g u_g)`, with `s_g = 2/q_g` for real data and 1 for complex data (conventions of [`Additive`](@ref), without effect if all the groups have the same exponent)
* multi-parameter multiplicative regularization (MPMR): `û = argmin ‖y - Hu‖² · Π_g R_g(L_g u_g)`, which yields one adaptive regularization parameter per group (Aucejo & De Smet, JSV 2020).

**Inputs**
- `prior` - `RegularizationTerm`: regularization term (`Lq`, `Lpq` or `Groups`)
- `multiparameter` - `Bool`: `false` for the OMR (default), `true` for the MPMR

**Outputs**
- `f` - `Multiplicative`: formulation, to be passed to [`solve`](@ref)

**Example**
```julia
sol = solve(prob, Multiplicative(Lq(1.0))) # λ adapted at each iteration (OMR)
G = Groups(1:10 => Lq(1.0), 11:30 => Lq(2.0))
sol = solve(prob, Multiplicative(G; multiparameter = true)) # one λ per group (MPMR)
sol.λ
```

**References**
- M. Aucejo, O. De Smet. A multiplicative regularization for force reconstruction. *Mechanical Systems and Signal Processing*, 85:730–745, 2017. [doi:10.1016/j.ymssp.2016.09.011](https://doi.org/10.1016/j.ymssp.2016.09.011)
- M. Aucejo, O. De Smet. Further investigation on "A multiplicative regularization for force reconstruction". *Mechanical Systems and Signal Processing*, 104:487–493, 2018. [doi:10.1016/j.ymssp.2017.11.026](https://doi.org/10.1016/j.ymssp.2017.11.026)
- M. Aucejo, O. De Smet. Multi-parameter multiplicative regularization: an application to force reconstruction problems. *Journal of Sound and Vibration*, 469:115135, 2020. [doi:10.1016/j.jsv.2019.115135](https://doi.org/10.1016/j.jsv.2019.115135)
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

**Example**
```julia
# R known up to a scale factor: the noise precision τn is estimated
sol = solve(prob, Bayesian(Lq(1.0); τn = Estimated()); R = σ² * I)
sol.hyper.τn
```
"""
struct Estimated end

"""
    Fixed()

Keeps the shape parameters `q_g` of the [`Bayesian`](@ref) formulation at the values given in the prior (`Lq(q_g)`).

**Example**
```julia
G = Groups(1:10 => Lq(0.5), 11:30 => Lq(2.0))
sol = solve(prob, Bayesian(G; q = Fixed()))
sol.hyper.q                                 # [0.5, 2.0]
```
"""
struct Fixed end

"""
    Bayesian(prior; τn = default, τs = Estimated(), q = Estimated(), shape_bounds = (0.05, 2.0))

Hierarchical Bayesian formulation (Aucejo & De Smet, MSSP 2016, 2019): normal likelihood of covariance `R/τn` (`R`: noise covariance given to [`solve`](@ref)) and, for each group, a generalized Gaussian prior on `L_g u_g` with shape `q_g` and precision `τs_g`:

    p(u, τn, τs, q | y) ∝ p(y | u, τn) Π_g p(L_g u_g | τs_g, q_g) p(τs_g) p(q_g) p(τn)

Each hyperparameter is either optimized (`Estimated()`) or fixed. Real and complex data lead to different distributions (real or circular complex normal and generalized Gaussian laws). Weakly informative Gamma hyperpriors are used for the estimated hyperparameters; the problem is normalized internally, so that they do not depend on the units of the data.

The posterior has several local modes: the MAP depends on the initial solution (keyword `init` of [`solve`](@ref)) and on the initial shapes given by `prior`. A start that is too regularized can lead to the degenerate mode `u ≈ 0`, sometimes with `sol.converged = true`.

With an [`ARD`](@ref) prior, `Bayesian(ARD())`, the model has one Gaussian prior precision per component of `L u` instead (Relevance Vector Regression, Tipping, JMLR 2001): the signal precisions are always estimated, and `q` and `shape_bounds` are not used.

**Inputs**
- `prior` - `RegularizationTerm`: `Lq` terms (possibly in `Groups`) giving the initial shapes `q_g` and the smoothing operators, or `ARD` terms (possibly in `Groups`, not mixed with `Lq` terms)
- `τn` - `Real` or `Estimated`: noise precision. `τn = 1` means that `R` is the exact noise covariance. By default, `τn = 1` when `R` is given to `solve`, estimated otherwise
- `τs` - `Estimated`, `Real` or `AbstractVector{<:Real}`: signal precisions (one value for  all groups or one per group); `Estimated()` only for an `ARD` prior
- `q` - `Estimated` or `Fixed`: shape parameters estimated, or kept at the values of `prior` (`Lq` terms)
- `shape_bounds` - `Tuple{Real,Real}`: search interval of the estimated shape parameters (`Lq` terms) (default `(0.05, 2.0)`, as in MSSP 2019; the posterior of `q` is not identified close to the lower bound, and smaller bounds slow down the mixing of the full Bayesian inference)

**Outputs**
- `f` - `Bayesian`: formulation, to be passed to [`solve`](@ref)

**Example**
```julia
sol = solve(prob, Bayesian(Lq(1.0)))              # MAP: u, τn, τs and q estimated
sol.hyper.τn, sol.hyper.τs, sol.hyper.q
sol = solve(prob, Bayesian(Lq(1.0); q = Fixed())) # shape kept at q = 1
sol = solve(prob, Bayesian(Lq(1.0)); R = σ² * I)  # known noise covariance: τn = 1
sol = solve(prob, Bayesian(Lq(1.0); τn = 1 / σ², τs = 10.0, q = Fixed())) # all hyperparameters known
```

**References**
- M. Aucejo, O. De Smet. Bayesian source identification using local priors. *Mechanical Systems and Signal Processing*, 66–67:120–136, 2016. [doi:10.1016/j.ymssp.2015.05.004](https://doi.org/10.1016/j.ymssp.2015.05.004)
- M. Aucejo, O. De Smet. An optimal Bayesian regularization for force reconstruction problems. *Mechanical Systems and Signal Processing*, 126:98–115, 2019. [doi:10.1016/j.ymssp.2019.02.021](https://doi.org/10.1016/j.ymssp.2019.02.021)
- M. E. Tipping. Sparse Bayesian learning and the relevance vector machine. *Journal of Machine Learning Research*, 1:211–244, 2001.
"""
struct Bayesian{R<:RegularizationTerm, N, S, Q<:Union{Estimated,Fixed}} <: Formulation
    prior::R
    τn::N
    τs::S
    q::Q
    shape_bounds::Tuple{Float64,Float64}
end

function Bayesian(prior::RegularizationTerm; τn = nothing, τs = Estimated(),
                  q::Union{Estimated,Fixed} = Estimated(), shape_bounds = (0.05, 2.0))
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
