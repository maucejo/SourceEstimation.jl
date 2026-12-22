# MCMC building blocks of the full Bayesian inference (Aucejo & De Smet, MSSP 2018) -----------
#
# * Gamma draws (full conditionals of the precisions, Eqs. (20)–(21)): Marsaglia–Tsang method;
# * inverse Gaussian draws (latent precisions of the exact scale-mixture sampler of u, q = 1): Michael–Schucany–Haas method;
# * exponentially tilted positive stable draws (latent precisions for 0 < q < 2): Kanter's representation and fast rejection;
# * univariate slice sampler (scale moves of the exact scale-mixture sampler);
# * constrained Hamiltonian Monte Carlo for the shape parameters (Section 3.2, Appendix B):
#   leapfrog integration, reflection on the bounds of the truncated hyperprior (Neal 2011,
#   Section 5.5.1.5);
# * convergence diagnostics of a single chain: integrated autocorrelation time (Geyer's initial
#   positive sequence), effective sample size and Geweke z-score; of several chains: rank-normalized
#   split R̂ and bulk effective sample size (Vehtari et al. 2021);
# * posterior model made of the chains (`MCMCPosterior`), used by `posterior_std`,
#   `posterior_covariance`, `posterior_samples` and `credible_interval`.

# Gamma distribution ---------------------------------------------------------------------------

"""
    rand_gamma(rng, α, β)

Draw from the Gamma distribution of shape `α` and rate `β` (density `∝ x^(α-1) exp(-β x)`), by
the method of Marsaglia & Tsang (ACM TOMS 2000); `α < 1` is reduced to `α + 1` by the boosting
`X U^(1/α)`.

**Inputs**
- `rng` - `AbstractRNG`: random number generator
- `α` - `Real`: shape, `α > 0`
- `β` - `Real`: rate, `β > 0`

**Outputs**
- `x` - `Float64`: random draw

**References**
- G. Marsaglia, W. W. Tsang. A simple method for generating gamma variables. *ACM Transactions on Mathematical Software*, 26(3):363–372, 2000. [doi:10.1145/358407.358414](https://doi.org/10.1145/358407.358414)
"""
function rand_gamma(rng::AbstractRNG, α::Real, β::Real)
    # NaN or infinite parameters would make the rejection loop below run forever
    (isfinite(α) && isfinite(β) && α > 0 && β > 0) ||
        throw(DomainError((α, β), "invalid parameters of the Gamma distribution (non-finite chain: diverging sampler)"))
    α < 1 && return rand_gamma(rng, α + 1, β) * rand(rng)^(1 / α)
    d = α - 1 / 3
    c = 1 / sqrt(9d)
    while true
        x = randn(rng)
        v = (1 + c * x)^3
        v > 0 || continue
        log(rand(rng)) < x^2 / 2 + d - d * v + d * log(v) && return d * v / β
    end
end

# Inverse Gaussian distribution ------------------------------------------------------------------

"""
    rand_invgauss(rng, μ, λ)

Draw from the inverse Gaussian distribution of mean `μ` and shape `λ` (density `∝ x^(-3/2) exp(-λ (x - μ)² / (2 μ² x))`), by the transformation with multiple roots of Michael, Schucany & Haas (Am. Stat. 1976): with `ν = z²`, `z ~ N(0, 1)`, the smaller root `x = μ / (1 + t + √(t (t + 2)))`, `t = μν / (2λ)` (written without cancellation), is kept with probability `μ / (μ + x)`, the other root `μ² / x` otherwise. `μ = Inf` gives the limit distribution, the Lévy distribution `λ / ν`. Full conditional of the latent precisions of the scale-mixture sampler ([`ScaleMixture`](@ref)) for `q = 1`.

**Inputs**
- `rng` - `AbstractRNG`: random number generator
- `μ` - `Real`: mean, `μ > 0` (`Inf` allowed)
- `λ` - `Real`: shape, `λ > 0`

**Outputs**
- `x` - `Float64`: random draw

**References**
- J. R. Michael, W. R. Schucany, R. W. Haas. Generating random variates using transformations with multiple roots. *The American Statistician*, 30(2):88–90, 1976. [doi:10.2307/2683801](https://doi.org/10.2307/2683801)
"""
function rand_invgauss(rng::AbstractRNG, μ::Real, λ::Real)
    (μ > 0 && isfinite(λ) && λ > 0) ||
        throw(DomainError((μ, λ), "invalid parameters of the inverse Gaussian distribution (non-finite chain: diverging sampler)"))
    ν = randn(rng)^2
    isinf(μ) && return Float64(λ / ν)
    t = μ * ν / (2λ)
    x = μ / (1 + t + sqrt(t * (t + 2)))
    return Float64(rand(rng) * (μ + x) <= μ ? x : μ^2 / x)
end

# Exponentially tilted positive stable distribution -------------------------------------------------

"""
    log_positive_stable(rng, α)

Logarithm of a draw `S` of the positive stable distribution of index `α ∈ (0, 1)`, with Laplace transform `E[exp(-t S)] = exp(-t^α)`, by Kanter's representation (Ann. Probab. 1975): `S = (A(U) / W)^((1-α)/α)`, `U ~ U(0, π)`, `W ~ Exp(1)`, `A(u) = (sin(αu)^α sin((1-α)u)^(1-α) / sin u)^(1/(1-α))`, evaluated in logarithms without the factor `1/(1-α)`:

    log S = log sin(αU) + (1-α)/α log sin((1-α)U) - (1/α) log sin U - (1-α)/α log W

**Inputs**
- `rng` - `AbstractRNG`: random number generator
- `α` - `Real`: stability index, `0 < α < 1`

**Outputs**
- `logS` - `Float64`: logarithm of the draw

**References**
- M. Kanter. Stable densities under change of scale and total variation inequalities. *The Annals of Probability*, 3(4):697–707, 1975. [doi:10.1214/aop/1176996309](https://doi.org/10.1214/aop/1176996309)
"""
function log_positive_stable(rng::AbstractRNG, α::Real)
    u = π * rand(rng)
    while iszero(u)
        u = π * rand(rng)
    end
    w = Random.randexp(rng)
    while iszero(w)
        w = Random.randexp(rng)
    end
    b = (1 - α) / α
    return log(sin(α * u)) + b * log(sin((1 - α) * u)) - log(sin(u)) / α - b * log(w)
end

# log(exp(a) + exp(b)) without overflow
logaddexp(a, b) = a == -Inf ? b : (b == -Inf ? a : max(a, b) + log1p(exp(-abs(a - b))))

"""
    log_tilted_stable(rng, α, c, λ)

Logarithm of a draw `X` of the exponentially tilted positive stable distribution, of density `∝ exp(-λ x) g(x)` where `g` is the density of `c^(1/α) S` (Laplace transform `exp(-c t^α)`, see [`log_positive_stable`](@ref)). The Laplace transform of `X` is `exp(-c ((λ + t)^α - λ^α))`, the `m`-th power of `exp(-(c/m) ((λ + t)^α - λ^α))`: `X` is the sum of `m` independent tilted variables of the same kind with `c/m` instead of `c`, each drawn by rejection from `(c/m)^(1/α) S` with acceptance probability `exp(-λ x)` (mean `exp(-c λ^α / m)`). With `m = ⌈c λ^α⌉`, every acceptance rate exceeds `1/e`, for an expected cost of at most `e m` stable draws (fast rejection, Hofert 2011). `α = 1` gives the point mass at `c`. Full conditional of the latent precisions of the scale-mixture sampler ([`ScaleMixture`](@ref)) for `q = 2α ≠ 1`.

**Inputs**
- `rng` - `AbstractRNG`: random number generator
- `α` - `Real`: stability index, `0 < α ≤ 1`
- `c` - `Real`: scale, `c > 0`
- `λ` - `Real`: tilting, `λ ≥ 0`

**Outputs**
- `logX` - `Float64`: logarithm of the draw (kept in logarithms: `X` can overflow for small `α`)

**References**
- M. Hofert. Efficiently sampling nested Archimedean copulas. *Computational Statistics & Data Analysis*, 55(1):57–70, 2011. [doi:10.1016/j.csda.2010.04.025](https://doi.org/10.1016/j.csda.2010.04.025)
"""
function log_tilted_stable(rng::AbstractRNG, α::Real, c::Real, λ::Real)
    (0 < α <= 1 && isfinite(c) && c > 0 && λ >= 0 && isfinite(λ)) ||
        throw(DomainError((α, c, λ), "invalid parameters of the tilted stable distribution (non-finite chain: diverging sampler)"))
    α == 1 && return Float64(log(c))
    cλ = c * λ^α                                   # expected number of stable draws / e
    cλ < 1e9 || throw(DomainError((α, c, λ), "tilted stable distribution with c λ^α = $cλ: too many stable draws (non-finite chain: diverging sampler)"))
    m = max(1, ceil(Int, cλ))
    lc = log(c / m) / α
    acc = -Inf
    for _ in 1:m
        while true
            ls = lc + log_positive_stable(rng, α)
            if Random.randexp(rng) >= λ * exp(ls)          # accepted with probability exp(-λ x)
                acc = logaddexp(acc, ls)
                break
            end
        end
    end
    return acc
end

# Full conditionals of the precisions (Gamma laws, Eqs. (20)–(21) of MSSP 2018) ---------------
#
# Bayesian model of `bayes.jl`: prior of group g ∝ τs^{kM/q} exp(-φ τs ‖v‖_q^q), likelihood
# ∝ τn^ν exp(-c τn ‖r‖²), hyperpriors Gamma(a, b) on
# τs_g and τn, a → 0 (`HYPER_A`), as for the MAP. The full conditionals are
#     τs_g | v, q ~ Gamma(a + k M / q, b + φ ‖v‖_q^q)
#     τn   | r    ~ Gamma(a + ν, b + c ‖r‖²)
# whose modes, w.r.t. log τs_g and log τn, are `signal_precision` and `noise_precision`.

draw_signal_precision(rng, F::Field, v, q) =
    rand_gamma(rng, HYPER_A + prior_dimension(F) * length(v) / q,
               HYPER_B + prior_factor(F, q) * sum(x -> abs(x)^q, v))

draw_noise_precision(rng, F::Field, N, r2) =
    rand_gamma(rng, HYPER_A + noise_exponent(F, N), HYPER_B + misfit_factor(F) * r2)

# Shape parameters: constrained HMC (Section 3.2, Appendix B) ----------------------------------

# Derivative of the factor φ of the prior with respect to q
prior_factor_derivative(::RealField, q) = -1 / q^2
prior_factor_derivative(::ComplexField, q) = zero(q)

"""
    shape_gradient(F, q, τ, logabs, M, bq = HYPER_BQ_MAP)

Derivative with respect to `q` of [`shape_objective`](@ref) (potential energy of the HMC update of the shape parameter, Eq. (B.4) of MSSP 2018, generalized to the real and complex models):

    -kM ψ(k/q)/q² + (kM/q²) log(φτ) - (kM/q) φ'/φ - (a_q + M - 1)/q + b_q + τ (φ' S + φ S')

with `S = Σ|vᵢ|^q`, `S' = Σ|vᵢ|^q log|vᵢ|`, `ψ` the digamma function.

**Inputs**
- `F` - `Field`: `RealField()` or `ComplexField()`
- `q` - `Real`: shape parameter
- `τ` - `Real`: precision of the group
- `logabs` - `AbstractVector{<:Real}`: `log|vᵢ|` of the non-zero components of the group
- `M` - `Integer`: number of components of the group
- `bq` - `Real`: rate of the hyperprior of `q`

**Outputs**
- `dJ` - `Real`: derivative of the objective

**References**
- M. Aucejo, O. De Smet. On a full Bayesian inference for force reconstruction problems. *Mechanical Systems and Signal Processing*, 104:36–59, 2018. [doi:10.1016/j.ymssp.2017.10.023](https://doi.org/10.1016/j.ymssp.2017.10.023)
"""
function shape_gradient(F::Field, q, τ, logabs, M, bq = HYPER_BQ_MAP)
    k, φ, dφ = prior_dimension(F), prior_factor(F, q), prior_factor_derivative(F, q)
    S = sum(x -> exp(q * x), logabs; init = 0.0)
    dS = sum(x -> x * exp(q * x), logabs; init = 0.0)
    return -k * M * digamma(k / q) / q^2 + (k * M / q^2) * log(φ * τ) - (k * M / q) * dφ / φ -
           (HYPER_AQ + M - 1) / q + bq + τ * (dφ * S + φ * dS)
end

"""
    collapsed_shape_objective(F, q, logabs, M)

Negative logarithm (up to a constant) of the full conditional of the shape parameter of a group with the signal precision integrated out. With the prior `p(v | τ, q) = [k-dimensional normalization]^M τ^(kM/q) exp(-φ τ S)`, `S = Σ|vᵢ|^q`, and the hyperprior `τ ~ Gamma(a, b)`, `a → 0`,

    ∫ τ^(kM/q + a - 1) exp(-(b + φ S) τ) dτ = Γ(a + kM/q) / (b + φ S)^(a + kM/q),

so that, with the terms of [`shape_objective`](@ref) that do not depend on `τ`,

    J(q) = M log Γ(k/q) - (kM/q) log φ - (a_q + M - 1) log q + b_q q - log Γ(a + kM/q) + (a + kM/q) log(b + φ S)

**Inputs**
- `F` - `Field`: `RealField()` or `ComplexField()`
- `q` - `Real`: shape parameter
- `logabs` - `AbstractVector{<:Real}`: `log|vᵢ|` of the non-zero components of the group
- `M` - `Integer`: number of components of the group

**Outputs**
- `J` - `Real`: value of the objective
"""
function collapsed_shape_objective(F::Field, q, logabs, M)
    k, φ = prior_dimension(F), prior_factor(F, q)
    S = sum(x -> exp(q * x), logabs; init = 0.0)
    α = HYPER_A + k * M / q
    return M * loggamma(k / q) - (k * M / q) * log(φ) - (HYPER_AQ + M - 1) * log(q) + HYPER_BQ_GIBBS * q -
           loggamma(α) + α * log(HYPER_B + φ * S)
end

"""
    collapsed_shape_gradient(F, q, logabs, M)

Derivative with respect to `q` of [`collapsed_shape_objective`](@ref): with `α = a + kM/q`, `β = b + φS`, `S' = Σ|vᵢ|^q log|vᵢ|`,

    -kM ψ(k/q)/q² + (kM/q²) log φ - (kM/q) φ'/φ - (a_q + M - 1)/q + b_q + (kM/q²) ψ(α) - (kM/q²) log β + α (φ' S + φ S')/β

**Inputs**
- `F` - `Field`: `RealField()` or `ComplexField()`
- `q` - `Real`: shape parameter
- `logabs` - `AbstractVector{<:Real}`: `log|vᵢ|` of the non-zero components of the group
- `M` - `Integer`: number of components of the group

**Outputs**
- `dJ` - `Real`: derivative of the objective
"""
function collapsed_shape_gradient(F::Field, q, logabs, M)
    k, φ, dφ = prior_dimension(F), prior_factor(F, q), prior_factor_derivative(F, q)
    S = sum(x -> exp(q * x), logabs; init = 0.0)
    dS = sum(x -> x * exp(q * x), logabs; init = 0.0)
    α, β = HYPER_A + k * M / q, HYPER_B + φ * S
    return -k * M * digamma(k / q) / q^2 + (k * M / q^2) * log(φ) - (k * M / q) * dφ / φ -
           (HYPER_AQ + M - 1) / q + HYPER_BQ_GIBBS + (k * M / q^2) * digamma(α) - (k * M / q^2) * log(β) +
           α * (dφ * S + φ * dS) / β
end

"""
State of the HMC update of a shape parameter: leapfrog step size, adapted during the burn-in,
and acceptance statistics after the burn-in.
"""
mutable struct ShapeSampler
    stepsize::Float64
    nsteps::Int
    accepted::Int
    proposed::Int
end

ShapeSampler(nsteps) = ShapeSampler(NaN, nsteps, 0, 0)

# Reflection on the bounds of the truncated hyperprior: the position is mirrored and the
# momentum reversed, which keeps the leapfrog map volume-preserving and reversible.
function reflect(q, p, (lb, ub))
    lb <= q <= ub && return q, p
    w = ub - lb
    abs(q - lb) < 1e6 * w || return oftype(q, lb), oftype(p, NaN)   # diverging trajectory (or NaN): rejected
    n = fld(q - lb, w)                            # number of walls crossed (signed)
    t = (q - lb) - n * w                          # position in [0, w)
    return isodd(n) ? (ub - t, -p) : (lb + t, p)
end

# Initial step size: a fraction of the posterior scale 1/√U''(q), U'' by finite differences
function initial_stepsize(U′, q, (lb, ub))
    h = 1e-4 * (ub - lb)
    a, b = max(lb, q - h), min(ub, q + h)
    curvature = abs(U′(b) - U′(a)) / (b - a)
    ε = isfinite(curvature) && curvature > 0 ? 0.5 / sqrt(curvature) : 0.1 * (ub - lb)
    return min(ε, (ub - lb) / 2)
end

"""
    hmc_shape!(rng, sampler, F, q, v, τ, bounds; adapt, iteration)

One constrained HMC update of the shape parameter of a group (Section 3.2 of MSSP 2018): momentum `p ~ N(0, 1)`, `nsteps` leapfrog steps of the Hamiltonian `U(q) + p²/2` (`U` = [`shape_objective`](@ref)) with reflection on the bounds, then Metropolis acceptance. During the burn-in (`adapt = true`), the step size is adapted towards an acceptance probability of 0.65 (Robbins–Monro on its logarithm).

**Inputs**
- `rng` - `AbstractRNG`: random number generator
- `sampler` - `ShapeSampler`: step size and acceptance statistics, updated
- `F` - `Field`: `RealField()` or `ComplexField()`
- `q` - `Real`: current shape parameter
- `v` - `AbstractArray`: components `L_g u_g` of the group
- `τ` - `Real`: precision of the group
- `bounds` - `Tuple{Real,Real}`: bounds of the truncated hyperprior
- `adapt` - `Bool`: adapt the step size (burn-in)
- `iteration` - `Integer`: iteration number (adaptation gain)

**Outputs**
- `q` - `Float64`: new shape parameter

**References**
- M. Aucejo, O. De Smet. On a full Bayesian inference for force reconstruction problems. *Mechanical Systems and Signal Processing*, 104:36–59, 2018. [doi:10.1016/j.ymssp.2017.10.023](https://doi.org/10.1016/j.ymssp.2017.10.023)
- R. M. Neal. MCMC using Hamiltonian dynamics. In *Handbook of Markov Chain Monte Carlo*, pp. 113–162. Chapman and Hall/CRC, 2011.
"""
function hmc_shape!(rng, s::ShapeSampler, F::Field, q, v, τ, bounds; adapt, iteration)
    logabs = [log(abs(x)) for x in v if !iszero(x)]
    M = length(v)
    return hmc_step!(rng, s, x -> shape_objective(F, x, τ, logabs, M, HYPER_BQ_GIBBS),
                     x -> shape_gradient(F, x, τ, logabs, M, HYPER_BQ_GIBBS),
                     q, bounds; adapt, iteration)
end

"""
    collapsed_hmc_shape!(rng, sampler, F, q, v, bounds; adapt, iteration)

HMC update of the shape parameter of a group from its full conditional *with the signal precision integrated out* (Gamma hyperprior, conjugate): potential energy [`collapsed_shape_objective`](@ref). Followed by a draw of `τs | v, q`, it draws `(q, τs)` jointly given `v`, which removes their posterior correlation (exact scale-mixture sampler, [`ScaleMixture`](@ref)). Same settings and adaptation as [`hmc_shape!`](@ref).

**Inputs**
- `rng` - `AbstractRNG`: random number generator
- `sampler` - `ShapeSampler`: step size and acceptance statistics, updated
- `F` - `Field`: `RealField()` or `ComplexField()`
- `q` - `Real`: current shape parameter
- `v` - `AbstractArray`: components `L_g u_g` of the group
- `bounds` - `Tuple{Real,Real}`: bounds of the truncated hyperprior
- `adapt` - `Bool`: adapt the step size (burn-in)
- `iteration` - `Integer`: iteration number (adaptation gain)

**Outputs**
- `q` - `Float64`: new shape parameter
"""
function collapsed_hmc_shape!(rng, s::ShapeSampler, F::Field, q, v, bounds; adapt, iteration)
    logabs = [log(abs(x)) for x in v if !iszero(x)]
    M = length(v)
    return hmc_step!(rng, s, x -> collapsed_shape_objective(F, x, logabs, M),
                     x -> collapsed_shape_gradient(F, x, logabs, M), q, bounds; adapt, iteration)
end

# One constrained HMC step of potential U (gradient U′) on the interval `bounds` (see `hmc_shape!`)
function hmc_step!(rng, s::ShapeSampler, U, U′, q, bounds; adapt, iteration)
    isnan(s.stepsize) && (s.stepsize = initial_stepsize(U′, q, bounds))

    ε = s.stepsize * (0.9 + 0.2 * rand(rng))     # jitter: avoids periodic trajectories
    p0 = randn(rng)
    x, p = float(q), p0
    p -= ε / 2 * U′(x)
    for step in 1:s.nsteps
        isfinite(p) || break                     # diverging trajectory: rejected below
        x, p = reflect(x + ε * p, p, bounds)
        step < s.nsteps && (p -= ε * U′(x))
    end
    p -= ε / 2 * U′(x)
    ΔH = isfinite(p) ? U(x) + p^2 / 2 - U(q) - p0^2 / 2 : Inf
    accept_prob = isfinite(ΔH) ? min(1.0, exp(-ΔH)) : 0.0
    accepted = rand(rng) < accept_prob

    if adapt
        s.stepsize *= exp((accept_prob - 0.65) / sqrt(iteration + 10))
        s.stepsize = min(s.stepsize, (bounds[2] - bounds[1]) / 2)
    else
        s.proposed += 1
        s.accepted += accepted
    end
    return accepted ? x : float(q)
end

acceptance_rate(s::ShapeSampler) = s.proposed == 0 ? NaN : s.accepted / s.proposed

# Univariate slice sampler ------------------------------------------------------------------------

"""
    slice_sample(rng, logp, x, w; maxsteps = 50)

One update of the univariate slice sampler (Neal, Ann. Stat. 2003): level `log y = logp(x) - E`, `E ~ Exp(1)`, interval of width `w` placed at random around `x` and stepped out (at most `maxsteps` steps in all, split at random between both sides), then shrunk towards `x` until a point of the slice is drawn. Leaves the density `∝ exp(logp)` invariant; `logp` may return `-Inf` or `NaN` (outside the support).

**Inputs**
- `rng` - `AbstractRNG`: random number generator
- `logp` - `Function`: logarithm of the target density, up to a constant
- `x` - `Real`: current point (`logp(x)` finite)
- `w` - `Real`: initial width of the interval

**Outputs**
- `x` - `Float64`: new point

**References**
- R. M. Neal. Slice sampling. *The Annals of Statistics*, 31(3):705–767, 2003. [doi:10.1214/aos/1056562461](https://doi.org/10.1214/aos/1056562461)
"""
function slice_sample(rng::AbstractRNG, logp, x::Real, w::Real; maxsteps::Integer = 50)
    inslice(z, y) = (lz = logp(z); !isnan(lz) && lz > y)
    y = logp(x) - Random.randexp(rng)
    L = x - w * rand(rng)
    R = L + w
    j = floor(Int, maxsteps * rand(rng))
    k = maxsteps - 1 - j
    while j > 0 && inslice(L, y)
        L -= w
        j -= 1
    end
    while k > 0 && inslice(R, y)
        R += w
        k -= 1
    end
    while true
        z = L + rand(rng) * (R - L)
        inslice(z, y) && return Float64(z)
        z < x ? (L = z) : (R = z)
    end
end

# Convergence diagnostics -------------------------------------------------------------------------

# Autocovariance of lag k of a centered chain z, divided by its length (BLAS dot product). The lags are computed on demand: the sums of the estimators below stop at the first non-positive pair, well before the length of a chain that mixes.
function autocovariance(z::AbstractVector{<:Real}, k)
    n = length(z)
    return @views dot(z[1:(n - k)], z[(k + 1):n]) / n
end

"""
    autocorrelation_time(x)

Integrated autocorrelation time `τ_int = 1 + 2 Σ_k ρ_k` of a chain, the sum being truncated by Geyer's initial positive sequence (sums of pairs of consecutive autocorrelations kept while positive).

**Inputs**
- `x` - `AbstractVector{<:Real}`: chain

**Outputs**
- `τ` - `Float64`: integrated autocorrelation time (`NaN` for a constant chain)

**References**
- C. J. Geyer. Practical Markov chain Monte Carlo. *Statistical Science*, 7(4):473–483, 1992. [doi:10.1214/ss/1177011137](https://doi.org/10.1214/ss/1177011137)
"""
function autocorrelation_time(x::AbstractVector{<:Real})
    n = length(x)
    n < 4 && return NaN
    z = x .- sum(x) / n
    c0 = autocovariance(z, 0)
    c0 > 0 || return NaN
    ρ(k) = autocovariance(z, k) / c0
    τ = -1.0                       # τ = -1 + 2 Σ_m Γ_m, Γ_m = ρ_{2m} + ρ_{2m+1}
    for m in 0:((n - 2) ÷ 2)
        Γ = (m == 0 ? 1.0 : ρ(2m)) + ρ(2m + 1)
        Γ > 0 || break
        τ += 2Γ
    end
    return max(τ, 1 / n)
end

"""
    effective_sample_size(x)

Effective sample size `n / τ_int` of a chain ([`autocorrelation_time`](@ref)).

**Inputs**
- `x` - `AbstractVector{<:Real}`: chain

**Outputs**
- `ess` - `Float64`: effective sample size (`NaN` for a constant chain)

**References**
- C. J. Geyer. Practical Markov chain Monte Carlo. *Statistical Science*, 7(4):473–483, 1992. [doi:10.1214/ss/1177011137](https://doi.org/10.1214/ss/1177011137)
"""
effective_sample_size(x::AbstractVector{<:Real}) = length(x) / autocorrelation_time(x)

# Variance of the mean of a chain: var(x) τ_int / n (spectral density at zero)
function mean_variance(x)
    n = length(x)
    μ = sum(x) / n
    return sum(xi -> (xi - μ)^2, x) / (n - 1) * autocorrelation_time(x) / n
end

"""
    geweke(x; first = 0.1, last = 0.5)

Geweke z-score of a chain: difference between the means of its first 10 % and last 50 %, divided by its standard error (variances of the means estimated from the autocorrelation time). `|z| ≲ 2` is consistent with a stationary chain.

**Inputs**
- `x` - `AbstractVector{<:Real}`: chain (after burn-in)
- `first` - `Real`: fraction of the chain at its beginning
- `last` - `Real`: fraction of the chain at its end

**Outputs**
- `z` - `Float64`: z-score (`NaN` for a constant chain)

**References**
- J. Geweke. Evaluating the accuracy of sampling-based approaches to the calculation of posterior moments. In *Bayesian Statistics 4*, pp. 169–193. Oxford University Press, 1992.
"""
function geweke(x::AbstractVector{<:Real}; first = 0.1, last = 0.5)
    n = length(x)
    a = view(x, 1:max(2, floor(Int, first * n)))
    b = view(x, (n - max(2, floor(Int, last * n)) + 1):n)
    return (sum(a) / length(a) - sum(b) / length(b)) / sqrt(mean_variance(a) + mean_variance(b))
end

# Multi-chain diagnostics (Vehtari et al. 2021) -----------------------------------------------------
#
# Chains as the columns of an `n × m` matrix. Each chain is split in two halves (a trend within a chain
# then shows as a difference between chains), the draws are replaced by the normal scores of their
# ranks (robust to heavy tails), and the potential scale reduction R̂ compares the variances between
# and within the chains. ESS: multi-chain autocorrelations, Geyer's initial positive and monotone
# sequence, on the same split, rank-normalized chains (bulk ESS).

"""
    split_chains(X)

Halves of the chains: the `n × m` matrix `X` (one chain per column) becomes a `⌊n/2⌋ × 2m` matrix (the middle draw of an odd chain is dropped).

**Inputs**
- `X` - `AbstractMatrix{<:Real}`: chains, one per column

**Outputs**
- `Xs` - `Matrix`: split chains
"""
function split_chains(X::AbstractMatrix{<:Real})
    n = size(X, 1)
    h = n ÷ 2
    return hcat(X[1:h, :], X[(n - h + 1):n, :])
end

"""
    rank_normalize(X)

Rank normalization of chains: each draw is replaced by `Φ⁻¹((r - 3/8) / (S + 1/4))`, `r` its rank among the `S` draws of all the chains (average rank for ties), `Φ` the standard normal distribution function.

**Inputs**
- `X` - `AbstractMatrix{<:Real}`: chains, one per column

**Outputs**
- `Z` - `Matrix{Float64}`: normal scores, same layout

**References**
- A. Vehtari, A. Gelman, D. Simpson, B. Carpenter, P.-C. Bürkner. Rank-normalization, folding, and localization: an improved R̂ for assessing convergence of MCMC. *Bayesian Analysis*, 16(2):667–718, 2021. [doi:10.1214/20-BA1221](https://doi.org/10.1214/20-BA1221)
"""
function rank_normalize(X::AbstractMatrix{<:Real})
    S = length(X)
    p = sortperm(vec(X))
    r = Matrix{Float64}(undef, size(X))
    i = 1
    while i <= S
        j = i
        while j < S && X[p[j + 1]] == X[p[i]]
            j += 1
        end
        for k in i:j
            r[p[k]] = (i + j) / 2
        end
        i = j + 1
    end
    return sqrt(2) .* erfinv.(2 .* (r .- 3 / 8) ./ (S + 1 / 4) .- 1)
end

# Potential scale reduction of chains (columns of X, m ≥ 2): √(var⁺ / W), var⁺ = (n-1)/n W + B/n
function potential_scale_reduction(X::AbstractMatrix{<:Real})
    n, m = size(X)
    μ = [sum(view(X, :, j)) / n for j in 1:m]
    W = sum(sum(abs2, view(X, :, j) .- μ[j]) / (n - 1) for j in 1:m) / m
    μm = sum(μ) / m
    B_n = sum(abs2, μ .- μm) / (m - 1)
    W > 0 || return NaN
    return sqrt(((n - 1) / n * W + B_n) / W)
end

"""
    rhat(X)

Rank-normalized split R̂ of Markov chains (Vehtari et al. 2021): the maximum of the bulk R̂ (potential scale reduction of Gelman & Rubin 1992, computed on the rank-normalized split chains) and of the tail R̂ (same, on the folded draws `|x - median|`). `R̂ ≈ 1` for chains that sample the same distribution; `R̂ > 1.01` signals chains that have not mixed (starting points not forgotten, trend, slow mixing). A single chain is split in two halves.

**Inputs**
- `X` - `AbstractMatrix{<:Real}` (`n × m`, one chain per column) or `AbstractVector{<:Real}` (one chain)

**Outputs**
- `R` - `Float64`: R̂ (`NaN` for constant or too short chains)

**References**
- A. Vehtari, A. Gelman, D. Simpson, B. Carpenter, P.-C. Bürkner. Rank-normalization, folding, and localization: an improved R̂ for assessing convergence of MCMC. *Bayesian Analysis*, 16(2):667–718, 2021. [doi:10.1214/20-BA1221](https://doi.org/10.1214/20-BA1221)
- A. Gelman, D. B. Rubin. Inference from iterative simulation using multiple sequences. *Statistical Science*, 7(4):457–472, 1992. [doi:10.1214/ss/1177011136](https://doi.org/10.1214/ss/1177011136)
"""
function rhat(X::AbstractMatrix{<:Real})
    size(X, 1) >= 4 || return NaN
    Xs = split_chains(X)
    bulk = potential_scale_reduction(rank_normalize(Xs))
    tail = potential_scale_reduction(rank_normalize(abs.(Xs .- median(Xs))))
    return max(bulk, tail)
end
rhat(x::AbstractVector{<:Real}) = rhat(reshape(x, :, 1))

# Multi-chain effective sample size (Vehtari et al. 2021, Eq. (10), as in Stan): combined
# autocorrelations ρ_t = 1 - (W - mean_j γ_{t,j}) / var⁺ (γ: autocovariances of the chains, divided by
# n), truncated and made monotone by Geyer's initial positive sequence
function multichain_ess(X::AbstractMatrix{<:Real})
    n, m = size(X)
    n >= 4 || return NaN
    μ = [sum(view(X, :, j)) / n for j in 1:m]
    Z = X .- transpose(μ)
    acov(t, j) = autocovariance(view(Z, :, j), t)
    W = sum(acov(0, j) for j in 1:m) / m * n / (n - 1)
    μm = sum(μ) / m
    varplus = (n - 1) / n * W + (m > 1 ? sum(abs2, μ .- μm) / (m - 1) : 0.0)
    varplus > 0 || return NaN
    ρ(t) = t == 0 ? 1.0 : 1 - (W - sum(acov(t, j) for j in 1:m) / m) / varplus
    τ, Pprev, k = -1.0, Inf, 0           # τ = -1 + 2 Σ_k P_k + ρ_{2K}, P_k = ρ_{2k} + ρ_{2k+1}
    while 2k + 1 < n
        P = ρ(2k) + ρ(2k + 1)
        P > 0 || break
        P = min(P, Pprev)
        τ += 2P
        Pprev = P
        k += 1
    end
    2k < n && (τ += max(0.0, ρ(2k)))      # first even lag left out (Stan's estimator)
    N = n * m
    return N / max(τ, 1 / log10(N))
end

"""
    ess_bulk(X)

Bulk effective sample size of Markov chains (Vehtari et al. 2021): multi-chain effective sample size of the rank-normalized split chains, i.e. the number of independent draws that would estimate the centre of the distribution (median, credible intervals) as precisely. The correlation of the draws of each chain and the disagreement between chains both reduce it. A few hundred is enough for medians and 95 % intervals.

**Inputs**
- `X` - `AbstractMatrix{<:Real}` (`n × m`, one chain per column) or `AbstractVector{<:Real}` (one chain)

**Outputs**
- `ess` - `Float64`: effective sample size (`NaN` for constant or too short chains)

**References**
- A. Vehtari, A. Gelman, D. Simpson, B. Carpenter, P.-C. Bürkner. Rank-normalization, folding, and localization: an improved R̂ for assessing convergence of MCMC. *Bayesian Analysis*, 16(2):667–718, 2021. [doi:10.1214/20-BA1221](https://doi.org/10.1214/20-BA1221)
- C. J. Geyer. Practical Markov chain Monte Carlo. *Statistical Science*, 7(4):473–483, 1992. [doi:10.1214/ss/1177011137](https://doi.org/10.1214/ss/1177011137)
"""
function ess_bulk(X::AbstractMatrix{<:Real})
    size(X, 1) >= 8 || return NaN
    return multichain_ess(rank_normalize(split_chains(X)))
end
ess_bulk(x::AbstractVector{<:Real}) = ess_bulk(reshape(x, :, 1))

# Posterior given by the chains -----------------------------------------------------------------

"""
Posterior of the full Bayesian inference, given by the Markov chains after burn-in (and thinning).

**Fields**
- `u` - `Array`: samples of the unknown, `nu × ns × n` (`n` draws of all the chains)
- `τn` - `Vector{Float64}`: chain of the noise precision
- `τs` - `Matrix{Float64}`: chains of the signal precisions (`G × n`; one row per component of `L u` for an `ARD` prior)
- `q` - `Matrix{Float64}`: chains of the shape parameters (`G × n`; no row for an `ARD` prior)
- `nchains` - `Int`: number of chains, whose draws are pooled chain after chain (`n = nchains × nsamples`)
"""
struct MCMCPosterior{T, A<:AbstractArray{T,3}}
    u::A
    τn::Vector{Float64}
    τs::Matrix{Float64}
    q::Matrix{Float64}
    nchains::Int
end

# Total number of draws (all the chains)
ndraws(P::MCMCPosterior) = size(P.u, 3)

# Draws of the chain, in the layout of μ (k evenly spaced draws, all of them by default)
function draw_posterior(rng, P::MCMCPosterior, μ, k)
    n = ndraws(P)
    k <= n || throw(ArgumentError("$k samples requested, but the chains contain $n draws: run the sampler longer (`Gibbs(; nsamples)`)"))
    idx = round.(Int, range(1, n; length = k))
    return reshape(P.u[:, :, idx], size(μ)..., k)
end

# Number of draws of `posterior_samples` (`nothing`: default of the posterior model) — the whole
# chain for the MCMC posterior, 10_000 for the Gaussian approximation
draw_count(P, k::Integer) = k
draw_count(::Posterior, ::Nothing) = 10_000
draw_count(P::MCMCPosterior, ::Nothing) = ndraws(P)
draw_count(P::SamplewisePosterior, ::Nothing) = draw_count(first(P.posteriors), nothing)

# Empirical covariance of the columns of X (n × k: k draws of a vector of size n)
function empirical_covariance(X::AbstractMatrix)
    k = size(X, 2)
    k > 1 || throw(ArgumentError("at least two draws are needed for a covariance"))
    Xc = X .- sum(X; dims = 2) ./ k
    return Hermitian(Xc * Xc' ./ (k - 1))
end

marginal_covariances(P::MCMCPosterior) =
    [empirical_covariance(P.u[:, j, :]) for j in axes(P.u, 2)]

full_covariance(P::MCMCPosterior) = empirical_covariance(reshape(P.u, :, ndraws(P)))

# Standard deviations directly from the chains (no covariance matrix)
function marginal_std(P::MCMCPosterior)
    k = ndraws(P)
    k > 1 || throw(ArgumentError("at least two draws are needed for a standard deviation"))
    μ = sum(P.u; dims = 3) ./ k
    return dropdims(sqrt.(sum(abs2, P.u .- μ; dims = 3) ./ (k - 1)); dims = 3)
end

# Entry-wise median of the draws (real and imaginary parts separately for complex unknowns)
entry_median(x::AbstractVector{<:Real}) = median(x)
entry_median(x::AbstractVector{<:Complex}) = complex(median(real(x)), median(imag(x)))
chain_median(U::AbstractArray{<:Any,3}) =
    [entry_median(view(U, i, j, :)) for i in axes(U, 1), j in axes(U, 2)]
