# Regularization parameter choice rules -------------------------------------------------
#
# All rules act on the spectral description of the weighted problem
#     min ‖y - H u‖² + λ ‖W^{1/2} L u‖²
# given by `spectrum` (SVD or generalized SVD): the filter factors are f = γ² / (γ² + λ).

"""
    select_parameter(rule, cache, L, W)

Regularization parameter `λ` of `min ‖y - Hu‖² + λ ‖W^{1/2} L u‖²` chosen by `rule`.

**Inputs**
- `rule` - `ParameterChoice` or `Real`: parameter choice rule (an `SCurve` must be converted by `spectral_rule`), or a fixed value
- `cache` - `DenseCache` or `BlockCache`: linear cache of the whitened problem
- `L` - `SmoothingOperator`: `IdentitySmoothing()` or `MatrixSmoothing`
- `W` - `AbstractMatrix{<:Real}`: weights (size of `L U`)

**Outputs**
- `λ` - `Real`: regularization parameter
"""
function select_parameter(rule::ParameterChoice, c, L::SmoothingOperator, W::AbstractMatrix{<:Real})
    s = spectrum(c, L, W)
    isempty(s.γ) && throw(ArgumentError("no regularized component: the parameter cannot be selected"))
    return select_parameter(rule, s, ndata(c))
end

# A fixed initial value given by the user
select_parameter(λ::Real, c, ::SmoothingOperator, ::AbstractMatrix{<:Real}) = float(λ)

# Search grid on λ, between the squares of the extreme (generalized) singular values
function lambda_grid(γ; npoints = 200)
    smax = maximum(γ)
    smin = max(minimum(γ), smax * 16eps())
    return exp10.(range(2log10(smax), 2log10(smin); length = npoints))
end

filter_factors(γ, λ) = @. γ^2 / (γ^2 + λ)

# ρ = ‖y - Hu‖² (increasing with λ) and ξ = ‖W^{1/2} L u‖² (decreasing with λ)
misfit(s, λ) = sum(((γ, β2),) -> (λ / (γ^2 + λ))^2 * β2, zip(s.γ, s.β2)) + s.δ0
seminorm(s, λ) = sum(((γ, β2),) -> (γ / (γ^2 + λ))^2 * β2, zip(s.γ, s.β2))

"""
    select_parameter(rule, s::NamedTuple, m)

Minimization of the criterion of `rule` w.r.t. `t = log₁₀ λ`: grid search on `lambda_grid`, then refinement by Brent's method ([`grid_minimize`](@ref)).

**Inputs**
- `rule` - `LCurve`, `GCV`, `BayesEstimator` or `UPRE`: parameter choice rule
- `s` - `NamedTuple`: spectral data `(γ, β2, δ0, nfree, nreg)` given by [`spectrum`](@ref)
- `m` - `Integer`: number of data

**Outputs**
- `λ` - `Real`: regularization parameter
"""
function select_parameter(rule::ParameterChoice, s::NamedTuple, m)
    J = criterion(rule, s, m)
    t = sort(log10.(lambda_grid(s.γ)))
    return exp10(grid_minimize(J, t))
end

"""
    criterion(rule, s, m)

Criterion minimized by a parameter choice rule (`-κ` for the L-curve).

**Inputs**
- `rule` - `ParameterChoice`: parameter choice rule defined by a minimization
- `s` - `NamedTuple`: spectral data `(γ, β2, δ0, nfree, nreg)`
- `m` - `Integer`: number of data

**Outputs**
- `J` - `Function`: criterion as a function of `t = log₁₀ λ`
"""
criterion(::LCurve, s, m) = t -> -lcurve_curvature(s, exp10(t))
criterion(::GCV, s, m) = t -> gcv_functional(s, exp10(t), m)
criterion(::BayesEstimator, s, m) = t -> bayes_functional(s, exp10(t), m)
criterion(rule::UPRE, s, m) = t -> upre_functional(s, exp10(t), m, rule.σ2)
criterion(::UCurve, s, m) = t -> ucurve_functional(s, exp10(t))
criterion(rule::Reginska, s, m) = t -> log(misfit(s, exp10(t))) + rule.μ * log(seminorm(s, exp10(t)))
criterion(rule::BayesianLCurve, s, m) = t -> curve_criterion(rule.criterion, bayesian_lcurve(rule.prior, s, exp10(t), m))

# Rules defined by an interior minimum ----------------------------------------------------
#
# The infimum of these criteria over λ is not informative: ρ ξ^μ → 0 for λ → ∞ (Reginska, 1996), and for λ → 0 if δ0 = 0; the U-curve is bounded for λ → 0 if δ0 > 0. The relevant point is a local minimum. Since ρ′ = -λ ξ′ and ξ′ < 0, the sign of the derivative of the criteria is known without computing ξ′, nor any difference of almost equal values:
#   (log ρ + μ log ξ)′ < 0  ⟺  μ ρ > λ ξ
#   (1/ρ + 1/(γ₁² ξ))′ < 0  ⟺  γ₁ √λ ξ > ρ
# `descent` returns a function of t = log₁₀ λ, positive where the criterion decreases.
#   (ζ + η)′ < 0             ⟺  γ₁² E(τs|ξ) > λ E(τn|ρ)      (Bayesian L-curve, see below)
const DescentRule = Union{UCurve,Reginska,BayesianLCurve{MarginalMAP}}
const InteriorRule = Union{DescentRule,BayesianLCurve{MinimumSpeed}}

descent(rule::Reginska, s, m) = t -> (λ = exp10(t); log(rule.μ * misfit(s, λ)) - log(λ * seminorm(s, λ)))
function descent(rule::BayesianLCurve{MarginalMAP}, s, m)
    γ1 = maximum(s.γ)
    return function (t)
        λ = exp10(t)
        (; ζ, η) = precision_branches(rule.prior, s, λ, m)
        return log(γ1^2 * η.mean) - log(λ * ζ.mean)
    end
end
function descent(::UCurve, s, m)
    γ1 = maximum(s.γ)
    return t -> (λ = exp10(t); log(γ1 * sqrt(λ) * seminorm(s, λ)) - log(misfit(s, λ)))
end

# Bayesian L-curve (Antoni et al., 2023) ----------------------------------------------------
#
# Branches ζ = -log Φ(c T; c m), η = -log Φ(c U; c K), where Φ(x; n) = ∫ τⁿ e^(-τx) p(τ) dτ, p being the hyperprior of the precision and c = 1/2 (real data) or 1 (complex data, Eq. (78)). T = ρ/s² and U = γ₁² ξ/s² are the squared norms in normalized units, s² being the mean square of the data. The derivatives of -log Φ w.r.t. x are E(τ|x) and -V(τ|x), the mean and the variance of the precision given x.
#
# For an ℓq term (generalized Gaussian prior, Eq. (74)), c K becomes k K/q and c U becomes φ R(Lu), with k = 1, φ = 1/q (real data) or k = 2, φ = 1 (complex data). In the weighted quadratic problem, the IR weights contain the factor s q/2 (`weight_scale`): ξ = R(Lu) for real data and (q/2) R(Lu) for complex data. With vanishing rates β, the MMAP is therefore the same, λ = (K/m) ρ/ξ, i.e. (K/m) ρ/R(Lu) for real data and (2K/(qm)) ρ/R(Lu) for complex data.

branch(p::GammaPrior, α, β, x, n) =
    (value = (α + n) * log(β + x), mean = (α + n) / (β + x), var = (α + n) / (β + x)^2)

# Generalized inverse Gaussian law of the precision given x
function branch(p::InverseGammaPrior, α, β, x, n)
    ν, z = n - α, 2 * sqrt(β * x)
    logK = log_besselk(ν, z)
    r = exp(log_besselk(ν + 1, z) - logK)                          # K_{ν+1}(z) / K_ν(z)
    a = sqrt(β / x)
    return (value = ν / 2 * log(x) - logK, mean = a * r, var = a^2 * (1 + 2 * (ν + 1) / z * r - r^2))
end

# Same law with ν = -1/2 and β = n τ (τ: guess value of the precision)
branch(p::SquareRootPrior, τ, x, n) =
    (value = 2 * sqrt(n * τ * x), mean = sqrt(n * τ / x), var = sqrt(n * τ / x) / 2x)

noise_branch(p::Union{GammaPrior,InverseGammaPrior}, x, n) = branch(p, p.αn, p.βn, x, n)
signal_branch(p::Union{GammaPrior,InverseGammaPrior}, x, n) = branch(p, p.αs, p.βs, x, n)
noise_branch(p::SquareRootPrior, x, n) = branch(p, p.τn, x, n)
signal_branch(p::SquareRootPrior, x, n) = branch(p, p.τs, x, n)

# log K_ν(z), without overflow: upward recurrence (stable) on the ratios K_{μ+1}/K_μ, from an order in [0, 1)
function log_besselk(ν, z)
    ν = abs(ν)
    n = floor(Int, ν)
    μ = ν - n
    k0 = besselkx(μ, z)
    logK = log(k0) - z
    r = besselkx(μ + 1, z) / k0
    for _ in 1:n
        logK += log(r)
        μ += 1
        r = 2μ / z + 1 / r
    end
    return logK
end

data_power(s, m) = (sum(s.β2) + s.δ0) / m

# Branches at λ: value, and mean and variance of the precisions
function precision_branches(p::PrecisionPrior, s, λ, m)
    a = s.factor / data_power(s, m)
    return (ζ = noise_branch(p, a * misfit(s, λ), s.factor * m),
            η = signal_branch(p, a * maximum(s.γ)^2 * seminorm(s, λ), s.factor * s.nreg))
end

"""
    bayesian_lcurve(prior, s, λ, m)

Branches of the Bayesian L-curve and their derivatives with respect to `log λ` (Antoni et al., 2023).

**Inputs**
- `prior` - `PrecisionPrior`: hyperpriors of the precisions
- `s` - `NamedTuple`: spectral data given by [`spectrum`](@ref)
- `λ` - `Real`: regularization parameter
- `m` - `Integer`: number of data

**Outputs**
- `curve` - `NamedTuple`: `ζ`, `η` (branches), `dζ`, `dη`, `d2ζ`, `d2η` (first and second derivatives)

**References**
- J. Antoni, J. Idier, S. Bourguignon. A Bayesian interpretation of the L-curve. *Inverse Problems*, 39(6):065016, 2023. [doi:10.1088/1361-6420/accdfc](https://doi.org/10.1088/1361-6420/accdfc)
"""
function bayesian_lcurve(p::PrecisionPrior, s, λ, m)
    (; ζ, η) = precision_branches(p, s, λ, m)
    # derivatives of ξ and ρ w.r.t. log λ, with dρ/dλ = -λ dξ/dλ
    ξ1 = -2λ * sum(((γ, β2),) -> γ^2 / (γ^2 + λ)^3 * β2, zip(s.γ, s.β2))
    ξ2 = ξ1 + 6λ^2 * sum(((γ, β2),) -> γ^2 / (γ^2 + λ)^4 * β2, zip(s.γ, s.β2))
    ρ1 = -λ * ξ1
    ρ2 = -λ * (ξ1 + ξ2)
    a = s.factor / data_power(s, m)
    b = a * maximum(s.γ)^2
    return (ζ = ζ.value, η = η.value, dζ = ζ.mean * a * ρ1, dη = η.mean * b * ξ1,
            d2ζ = ζ.mean * a * ρ2 - ζ.var * (a * ρ1)^2, d2η = η.mean * b * ξ2 - η.var * (b * ξ1)^2)
end

# Criteria, to be minimized
curve_criterion(::MarginalMAP, c) = c.ζ + c.η
curve_criterion(::MaximumCurvature, c) = -(c.dζ * c.d2η - c.d2ζ * c.dη) / (c.dζ^2 + c.dη^2)^(3 / 2)
curve_criterion(::MinimumSpeed, c) = c.dζ^2 + c.dη^2
curve_criterion(::MaximumAngularSpeed, c) = -(c.dζ * c.d2η - c.d2ζ * c.dη) / (c.dζ^2 + c.dη^2)

# Rules defined by an equation ------------------------------------------------------------

"""
S-curve in terms of the weighted problem: `‖W^{1/2} L u‖² = ξ` (see [`spectral_rule`](@ref)).
"""
struct SeminormTarget <: ParameterChoice
    ξ::Float64
end
const TargetRule = Union{Discrepancy,SeminormTarget}

# Increasing function of t = log₁₀ λ whose root is the parameter, and its limits for λ → 0 and λ → ∞
function target_equation(rule::Discrepancy, s, m)
    target = rule.τ^2 * m * rule.σ2
    return t -> misfit(s, exp10(t)) - target, s.δ0 - target, s.δ0 + sum(s.β2) - target
end
target_equation(rule::SeminormTarget, s, m) =
    t -> rule.ξ - seminorm(s, exp10(t)), rule.ξ - sum(s.β2 ./ s.γ .^ 2), rule.ξ

"""
    find_parameter(rule, s, m)

Regularization parameter of the rules that may have no solution: interior minimum of a criterion ([`UCurve`](@ref), [`Reginska`](@ref), [`BayesianLCurve`](@ref) with `MarginalMAP` or `MinimumSpeed`), or root of an equation ([`Discrepancy`](@ref), S-curve).

**Inputs**
- `rule` - `ParameterChoice`: parameter choice rule
- `s` - `NamedTuple`: spectral data given by [`spectrum`](@ref)
- `m` - `Integer`: number of data

**Outputs**
- `λ` - `Real`: regularization parameter; if the rule has no solution, that of the L-curve (interior minimum) or the closest bound of the search interval (equation)
- `found` - `Bool`: does the rule have a solution?
"""
function find_parameter(rule::InteriorRule, s, m)
    t = interior_parameter(rule, s, m, sort(log10.(lambda_grid(s.γ))))
    isnan(t) && return select_parameter(LCurve(), s, m), false
    return exp10(t), true
end

interior_parameter(rule, s, m, t) = interior_minimum(criterion(rule, s, m), t)
function interior_parameter(rule::DescentRule, s, m, t)
    J, g = criterion(rule, s, m), descent(rule, s, m)
    d = g.(t)
    best, Jbest = NaN, Inf
    for i in 1:(length(t) - 1)
        d[i] > 0 && d[i + 1] <= 0 || continue
        x = bisect(g, t[i], t[i + 1])
        Jx = J(x)
        Jx < Jbest && ((best, Jbest) = (x, Jx))   # several local minima: the lowest one
    end
    return best
end

function find_parameter(rule::TargetRule, s, m)
    f, f0, f∞ = target_equation(rule, s, m)
    grid = lambda_grid(s.γ)
    lo, hi = log10(last(grid)), log10(first(grid)) + 8     # hi: u ≈ 0
    f0 < 0 || return exp10(lo), false                      # not reached even without regularization
    f∞ > 0 || return exp10(hi), false                      # satisfied by u = 0
    while f(lo) > 0 && lo > -300
        lo -= 2
    end
    f(lo) < 0 || return exp10(lo), false
    f(hi) > 0 || return exp10(hi), false
    return exp10(bisect(f, lo, hi)), true
end

select_parameter(rule::Union{InteriorRule,TargetRule}, s::NamedTuple, m) = first(find_parameter(rule, s, m))

"""
    spectral_rule(rule, reg, U, W)

Rule expressed in terms of the weighted quadratic problem solved at each IR iteration. The level `R(L u)` of an S-curve is converted into a value of `‖W^{1/2} L u‖²` with the ratio of these two quantities for the current iterate (1 for real data and `q/2` for complex data, for undamped IR weights): at the fixed point, the level is reached exactly, whatever the damping and the exponents of the groups. The other rules are unchanged.

**Inputs**
- `rule` - `ParameterChoice`: parameter choice rule
- `reg` - `Regularization`: assembled regularization
- `U` - `AbstractMatrix` or `Nothing`: current iterate (`nothing` for quadratic terms, whose weights are constant)
- `W` - `AbstractMatrix{<:Real}`: IR weights

**Outputs**
- `rule` - `ParameterChoice`: rule accepted by [`select_parameter`](@ref)
"""
spectral_rule(rule::ParameterChoice, reg, U, W) = rule
spectral_rule(rule::SCurve, reg, ::Nothing, W) = SeminormTarget(rule.level)
function spectral_rule(rule::SCurve, reg, U::AbstractMatrix, W)
    V = apply(reg.L, U)
    ξ, r = sum(((w, v),) -> w * abs2(v), zip(W, V)), penalty(reg, V)
    return SeminormTarget(r > 0 ? rule.level * ξ / r : rule.level)
end

# Does the parameter satisfy the rule, for the solution U and its weights W? (`nothing`: rule always defined)
rule_satisfied(rule, c, reg, U, W) = nothing
rule_satisfied(rule::SCurve, c, reg, U, W) = rule_satisfied(spectral_rule(rule, reg, U, W), c, reg, U, W)
rule_satisfied(rule::Union{InteriorRule,TargetRule}, c, reg, U, W) =
    last(find_parameter(rule, spectrum(c, reg.L, W), ndata(c)))

"""
    lcurve_curvature(s, λ)

Signed curvature of the L-curve in log-log scale, `(log ‖y - Hu‖, log ‖W^{1/2} L u‖)`, positive at its corner (Hansen & O'Leary, 1993). With `ρ = ‖y - Hu‖²`, `ξ = ‖W^{1/2} L u‖²` and the functional `‖y - Hu‖² + λ ‖W^{1/2} L u‖²`, `ρ′ = -λ ξ′` and `ρ″ = -ξ′ - λ ξ″` (derivatives w.r.t. `λ`), so that

    κ = 2 (ξρ / |ξ′|) (ξρ + λ ξ′ρ + λ² ξξ′) / (λ² ξ² + ρ²)^{3/2}

which does not depend on the units of `y`, `H` and `u`.

**Inputs**
- `s` - `NamedTuple`: spectral data `(γ, β2, δ0)`
- `λ` - `Real`: regularization parameter

**Outputs**
- `κ` - `Real`: curvature

**References**
- P. C. Hansen, D. P. O'Leary. The use of the L-curve in the regularization of discrete ill-posed problems. *SIAM Journal on Scientific Computing*, 14(6):1487–1503, 1993. [doi:10.1137/0914086](https://doi.org/10.1137/0914086)
"""
function lcurve_curvature(s, λ)
    (; γ, β2) = s
    ξ, ρ = seminorm(s, λ), misfit(s, λ)
    dξ = -2 * sum(@. γ^2 / (γ^2 + λ)^3 * β2)      # dξ/dλ < 0
    return 2ξ * ρ / abs(dξ) * (ξ * ρ + λ * dξ * ρ + λ^2 * ξ * dξ) / (λ^2 * ξ^2 + ρ^2)^(3 / 2)
end

"""
    gcv_functional(s, λ, m)

Generalized cross validation functional (Golub, Heath & Wahba, 1979).

**Inputs**
- `s` - `NamedTuple`: spectral data `(γ, β2, δ0, nfree)`
- `λ` - `Real`: regularization parameter
- `m` - `Integer`: number of data

**Outputs**
- `G` - `Real`: `‖y - Hu‖² / (m - nfree - Σ fᵢ)²`

**References**
- G. H. Golub, M. Heath, G. Wahba. Generalized cross-validation as a method for choosing a good ridge parameter. *Technometrics*, 21(2):215–223, 1979. [doi:10.1080/00401706.1979.10489751](https://doi.org/10.1080/00401706.1979.10489751)
"""
function gcv_functional(s, λ, m)
    return misfit(s, λ) / (m - s.nfree - sum(filter_factors(s.γ, λ)))^2
end

"""
    upre_functional(s, λ, m, σ2)

Unbiased estimate of the predictive risk `E‖H(u - u_true)‖² / m` (Lin & Wohlberg, 2008).

**Inputs**
- `s` - `NamedTuple`: spectral data `(γ, β2, δ0, nfree)`
- `λ` - `Real`: regularization parameter
- `m` - `Integer`: number of data
- `σ2` - `Real`: noise variance

**Outputs**
- `P` - `Real`: `(‖y - Hu‖² + 2σ² (nfree + Σ fᵢ)) / m - σ²`
"""
upre_functional(s, λ, m, σ2) = (misfit(s, λ) + 2σ2 * (s.nfree + sum(filter_factors(s.γ, λ)))) / m - σ2

"""
    ucurve_functional(s, λ)

U-curve `1/‖y - Hu‖² + 1/(γ₁² ‖W^{1/2} L u‖²)` (Krawczyk-Stańdo & Rudnicki, 2007). The factor `γ₁²` (largest squared generalized singular value) corresponds to an operator normalized to `γ₁ = 1`: the two terms have the same unit and, in these units, the minimum lies between `γᵣ^(4/3)` and 1, i.e. inside the search grid.

**Inputs**
- `s` - `NamedTuple`: spectral data `(γ, β2, δ0)`
- `λ` - `Real`: regularization parameter

**Outputs**
- `U` - `Real`: value of the U-curve
"""
ucurve_functional(s, λ) = 1 / misfit(s, λ) + 1 / (maximum(s.γ)^2 * seminorm(s, λ))

"""
    bayes_functional(s, λ, m)

Functional `J_MAP` of the Bayesian estimator (Pereira et al., 2015): negative logarithm, up to a constant, of the marginal posterior of `λ` given all the data, `y ~ N_c(0, α (λ I + H (Lᴴ W L)⁻¹ Hᴴ))`, the prior variance `α` being integrated out (flat priors on the noise and prior variances).

With `N = m - nfree` data (the unregularized components fit `nfree` of them exactly) and `M ≤ N` regularized components, the `N - M` other data (over-determined problem) lie outside the range of `H`: their generalized singular value is zero, and `δ0` is their energy.

**Inputs**
- `s` - `NamedTuple`: spectral data `(γ, β2, δ0, nfree)`
- `λ` - `Real`: regularization parameter
- `m` - `Integer`: number of data

**Outputs**
- `J` - `Real`: `Σᵢ log(γᵢ² + λ) + (N - M) log λ + (N - 2) log α̂`, `α̂ = (Σᵢ |βᵢ|²/(γᵢ² + λ) + δ0/λ) / N`

**References**
- A. Pereira, J. Antoni, Q. Leclère. Empirical Bayesian regularization of the inverse acoustic problem. *Applied Acoustics*, 97:11–29, 2015. [doi:10.1016/j.apacoust.2015.03.008](https://doi.org/10.1016/j.apacoust.2015.03.008)
"""
function bayes_functional(s, λ, m)
    (; γ, β2, δ0, nfree) = s
    M, N = length(γ), m - nfree
    d = @. γ^2 + λ
    α = (sum(β2 ./ d) + δ0 / λ) / N                 # most probable prior variance given λ
    return sum(log, d) + (N - M) * log(λ) + (N - 2) * log(α)
end

"""
    select_parameter(::Heuristic, cache, L, W)

Heuristic initial parameter (Aucejo & De Smet, MSSP 2017): median of a geometric grid spanning the admissible range of the squared (generalized) singular values, i.e. their geometric mean. When the problem is rank deficient, the lower bound is `16 eps` times the upper one.

**Inputs**
- `cache` - `DenseCache` or `BlockCache`: linear cache of the whitened problem
- `L` - `SmoothingOperator`: `IdentitySmoothing()` or `MatrixSmoothing`
- `W` - `AbstractMatrix{<:Real}`: weights (size of `L U`)

**Outputs**
- `α0` - `Real`: initial regularization parameter

**References**
- M. Aucejo, O. De Smet. A multiplicative regularization for force reconstruction. *Mechanical Systems and Signal Processing*, 85:730–745, 2017. [doi:10.1016/j.ymssp.2016.09.011](https://doi.org/10.1016/j.ymssp.2016.09.011)
"""
function select_parameter(::Heuristic, c::Union{DenseCache,BlockCache}, L::SmoothingOperator,
                          W::AbstractMatrix{<:Real})
    s = extreme_eigenvalues(c, L, W)
    smin = max(s.min, s.max * 16eps())
    return sqrt(s.max * smin)
end

function extreme_eigenvalues(c::DenseCache, L, W)
    s = spectrum(c, L, W)
    full = length(s.γ) + s.nfree >= size(c.H, 2)
    return (min = full ? minimum(s.γ)^2 : 0.0, max = maximum(s.γ)^2)
end

function extreme_eigenvalues(c::BlockCache, L, W)
    s = [extreme_eigenvalues(c.blocks[j], L, view(W, :, j:j)) for j in 1:c.ns]
    return (min = minimum(x -> x.min, s), max = maximum(x -> x.max, s))
end

"""
    lambda_max(cache)

Value `‖2 Hᴴ y‖∞` used by [`LambdaMax`](@ref) and by the element-wise algorithm of `Bayesian(ARD())` (computed per sample for a block-diagonal operator).

**Inputs**
- `cache` - `DenseCache` or `BlockCache`: linear cache of the whitened problem

**Outputs**
- `λ` - `Real` (dense operator) or `Vector{<:Real}` (block-diagonal operator, one per sample)
"""
lambda_max(c::Union{DenseCache,SparseCache}) = norm(2 .* c.Hty, Inf)
lambda_max(c::BlockCache) = [lambda_max(b) for b in c.blocks]

# LambdaMax(): ‖2 Hᴴ y‖∞ over the whole problem
select_parameter(::LambdaMax, c, L::SmoothingOperator, W::AbstractMatrix{<:Real}) = maximum(lambda_max(c))
