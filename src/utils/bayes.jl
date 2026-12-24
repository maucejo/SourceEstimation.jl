# Bayesian model (Aucejo & De Smet, MSSP 2019): distributions and full conditionals ------------
#
# Real and complex data lead to different distributions, selected by dispatch on the field
# of the data. With N data and, in group g, M_g components v = L_g u_g:
#
#                     real                                          complex (circular)
#   likelihood        (τn/2π)^{N/2} exp(-τn ‖r‖²/2)                 (τn/π)^N exp(-τn ‖r‖²)
#   prior (per comp.) q^{1-1/q} τs^{1/q} / (2Γ(1/q)) exp(-τs|v|^q/q)  q τs^{2/q} / (2πΓ(2/q)) exp(-τs|v|^q)
#
# i.e. exp(-c τn ‖r‖²) and exp(-φ τs |v|^q) with c = 1/2, φ = 1/q (real) and c = φ = 1
# (complex); for q = 2, both priors are normal laws of precision τs. With λ_g = τs_g / τn,
# the MAP in u is
#     real:    ½‖r‖² + Σ_g (λ_g/q_g) ‖v_g‖_q^q
#     complex:  ‖r‖² + Σ_g  λ_g      ‖v_g‖_q^q
# i.e. ‖r‖² + Σ_g λ_g s_g ‖v_g‖_q^q with s_g = φ_g / c (2/q_g real, 1 complex: `penalty_scale`). It is the problem of all the formulations: the scale s is included in the IR weights and in the penalties (`reweight!`), so that λ_g = τs_g / τn, D = λW and the prior precision τs W hold for real and complex data.

"""Field of the data, selecting the real or complex Bayesian model."""
abstract type Field end
struct RealField <: Field end
struct ComplexField <: Field end

field(::Type{<:Real}) = RealField()
field(::Type{<:Complex}) = ComplexField()

# Exponent of τn in the likelihood: N/2 (real), N (complex)
noise_exponent(::RealField, N) = N / 2
noise_exponent(::ComplexField, N) = N

# Factor c of the data misfit in the likelihood exponent: τn c ‖r‖²
misfit_factor(::RealField) = 1 / 2
misfit_factor(::ComplexField) = 1

# Real dimension k of one component: prior normalization (φ τs)^{k/q} / Γ(k/q)
prior_dimension(::RealField) = 1
prior_dimension(::ComplexField) = 2

# Factor φ of the norm in the prior exponent: φ τs ‖v‖_q^q
prior_factor(::RealField, q) = 1 / q
prior_factor(::ComplexField, q) = one(q)

# Scale s = φ / c of a penalty ‖v‖_q^q with respect to the misfit ‖r‖²: the problem solved is ‖r‖² + λ s ‖v‖_q^q, with λ = τs / τn
penalty_scale(::RealField, q) = 2 / q
penalty_scale(::ComplexField, q) = one(q)

# Factor s q/2 of the IR weights, derivative of s ‖v‖_q^q with respect to v̄: W = s q/2 |v|^(q-2)
weight_scale(::RealField, q) = one(q)
weight_scale(::ComplexField, q) = q / 2

# Hyperpriors, common to the MAP and to the Gibbs sampler except for the rate of the shapes (theory page "Bayesian regularization", section "Hyperpriors"):
#
#   τs_g, τn   Gamma(a, b),    a → 0   i.e. p(τ) ∝ 1/τ (Jeffreys)
#   τᵢ (ARD)   Gamma(aᵢ, b),   aᵢ = 1  flat
#   q_g        Gamma(a_q, b_q), a_q = 1 i.e. p(q) ∝ exp(-b_q q), truncated to `shape_bounds`
#
# Precisions τs_g and τn. A change of unit u → s u turns τs into s^(-q) τs: a flat hyperprior (a = 1, MSSP 2018) would multiply the prior of q by a factor s^(±q), whereas dτ/τ is invariant. The MAP maximizes the posterior density of (u, log τs, log τn, q): its updates are the modes of the Gamma full conditionals w.r.t. log τ, shape/rate. They are equal to the modes w.r.t. τ, (shape - 1)/rate, obtained with a flat hyperprior: the MAP of MSSP 2019 (a = 1) is unchanged.
const HYPER_A = 0.0

# Rate b of all the precisions. It is relative: the Bayesian problems are solved in normalized units (`scaling.jl`), in which the mean power P = ‖y‖²/N of the (whitened) data is 1, so that b = 1e-10 stands for 1e-10 P in the units of the data (same convention as the noise estimation of StructuralVibration.jl).
const HYPER_B = 1e-10

# Element-wise precisions of the ARD prior: flat hyperprior (Tipping, JMLR 2001, takes a → 0 instead, i.e. uniform in log τᵢ; the MAP updates are the same). There is no shape to estimate, hence no dependence on the unit of u to remove, and with 1/τᵢ the posterior median of the Gibbs sampler is no longer sparse. The MAP updates are the modes w.r.t. τᵢ.
const HYPER_A_ARD = 1.0

# Shapes q_g. The rate is the only difference between the two algorithms: almost flat for the MAP, for which a larger rate degrades the reconstruction of distributed regions; b_q = 1 for the Gibbs sampler (mild preference for sparse shapes), which explores the whole posterior and would otherwise visit its second mode, near q = 2, for sparse sources.
const HYPER_AQ = 1.0
const HYPER_BQ_MAP = 1e-4
const HYPER_BQ_GIBBS = 1.0

shape(t::Lq) = t.q
shape(t::NormTerm) =
    throw(ArgumentError("the Bayesian formulation requires Lq terms (generalized Gaussian priors), got $(typeof(t))"))

"""
    shape_objective(F, q, τ, logabs, M, bq = HYPER_BQ_MAP)

Negative log full conditional of the shape parameter `q` of a group:

    M log Γ(k/q) - (kM/q) log(φ τ) - (a_q + M - 1) log q + b_q q + φ τ Σ|vᵢ|^q

with `k = 1`, `φ = 1/q` (real) or `k = 2`, `φ = 1` (complex).

**Inputs**
- `F` - `Field`: `RealField()` or `ComplexField()`
- `q` - `Real`: shape parameter
- `τ` - `Real`: precision of the group
- `logabs` - `AbstractVector{<:Real}`: `log|vᵢ|` of the non-zero components of the group
- `M` - `Integer`: number of components of the group
- `bq` - `Real`: rate of the hyperprior of `q` (`HYPER_BQ_MAP` for the MAP, `HYPER_BQ_GIBBS` for the Gibbs sampler)

**Outputs**
- `J` - `Real`: value of the objective
"""
function shape_objective(F::Field, q, τ, logabs, M, bq = HYPER_BQ_MAP)
    k, φ = prior_dimension(F), prior_factor(F, q)
    s = sum(x -> exp(q * x), logabs; init = 0.0)
    return M * loggamma(k / q) - (k * M / q) * log(φ * τ) - (HYPER_AQ + M - 1) * log(q) +
           bq * q + φ * τ * s
end

"""
    optimal_shape(F, v, τ, (lb, ub); npoints = 200)

Optimal shape parameter of a group (grid search refined by Brent's method).

**Inputs**
- `F` - `Field`: `RealField()` or `ComplexField()`
- `v` - `AbstractArray`: components `L_g u_g` of the group
- `τ` - `Real`: precision of the group
- `(lb, ub)` - `Tuple{Real,Real}`: search interval
- `npoints` - `Integer`: number of points of the search grid

**Outputs**
- `q` - `Real`: mode of the full conditional of the shape parameter
"""
function optimal_shape(F::Field, v, τ, (lb, ub); npoints = 200)
    logabs = [log(abs(x)) for x in v if !iszero(x)]
    M = length(v)
    return grid_minimize(q -> shape_objective(F, q, τ, logabs, M), range(lb, ub; length = npoints))
end

"""
    signal_precision(F, v, q)

Mode, with respect to `log τs`, of the full conditional `Gamma(a + k M / q, b + φ Σ|vᵢ|^q)` of the precision of a group.

**Inputs**
- `F` - `Field`: `RealField()` or `ComplexField()`
- `v` - `AbstractArray`: components `L_g u_g` of the group
- `q` - `Real`: shape parameter of the group

**Outputs**
- `τs` - `Real`: signal precision `(a + k M / q) / (b + φ Σ|vᵢ|^q)` (`k = 1, φ = 1/q`
  real, `k = 2, φ = 1` complex)
"""
signal_precision(F::Field, v, q) =
    (HYPER_A + prior_dimension(F) * length(v) / q) /
    (HYPER_B + prior_factor(F, q) * sum(x -> abs(x)^q, v))

"""
    noise_precision(F, N, r2)

Mode, with respect to `log τn`, of the full conditional `Gamma(a + ν, b + c r2)` of the noise precision.

**Inputs**
- `F` - `Field`: `RealField()` or `ComplexField()`
- `N` - `Integer`: number of data
- `r2` - `Real`: squared (whitened) data misfit `‖y - Hu‖²`

**Outputs**
- `τn` - `Real`: noise precision `(a + ν) / (b + c r2)` (`ν = N/2, c = 1/2` real,
  `ν = N, c = 1` complex)
"""
noise_precision(F::Field, N, r2) =
    (HYPER_A + noise_exponent(F, N)) / (HYPER_B + misfit_factor(F) * r2)

"""
    elementwise_precision(F, V)

Mode, with respect to `τᵢ`, of the full conditional `Gamma(aᵢ + k/2, b + φ |vᵢ|²)` of the precision of each component of `V`, for a Gaussian prior
(`q = 2`) with one precision per component (element-wise Bayesian model).

**Inputs**
- `F` - `Field`: `RealField()` or `ComplexField()`
- `V` - `AbstractArray`: components `L u`

**Outputs**
- `τ` - `Array{<:Real}`: precisions `(aᵢ + k/2 - 1) / (b + φ |vᵢ|²)`, with the layout of `V`
  (`1/(|vᵢ|² + 2b)` real, `1/(|vᵢ|² + b)` complex, `aᵢ = 1`)
"""
function elementwise_precision(F::Field, V)
    return elementwise_precision!(similar(V, real(eltype(V))), F, V)
end

# In-place version: τ .= (aᵢ + k/2 - 1) / (b + φ |v|²)
function elementwise_precision!(τ, F::Field, V)
    k, φ = prior_dimension(F), prior_factor(F, 2.0)
    @. τ = (HYPER_A_ARD + k / 2 - 1) / (HYPER_B + φ * abs2(V))
    return τ
end
