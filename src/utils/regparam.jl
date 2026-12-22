# Regularization parameter choice rules -------------------------------------------------
#
# All rules act on the spectral description of the weighted problem
#     min ‖y - H u‖² + λ ‖W^{1/2} L u‖²
# given by `spectrum` (SVD or generalized SVD): the filter factors are f = γ² / (γ² + λ).

"""
    select_parameter(rule, cache, L, W)

Regularization parameter `λ` of `min ‖y - Hu‖² + λ ‖W^{1/2} L u‖²` chosen by `rule`.

**Inputs**
- `rule` - `ParameterChoice` or `Real`: `LCurve()`, `GCV()`, `BayesEstimator()`,
  `Heuristic()`, or a fixed value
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

"""
    select_parameter(rule, s::NamedTuple, m)

Minimization of the criterion of `rule` w.r.t. `t = log₁₀ λ`: grid search on `lambda_grid`, then refinement by Brent's method ([`grid_minimize`](@ref)).

**Inputs**
- `rule` - `LCurve`, `GCV` or `BayesEstimator`: parameter choice rule
- `s` - `NamedTuple`: spectral data `(γ, β2, δ0, nfree)` given by [`spectrum`](@ref)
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
- `rule` - `LCurve`, `GCV` or `BayesEstimator`: parameter choice rule
- `s` - `NamedTuple`: spectral data `(γ, β2, δ0, nfree)`
- `m` - `Integer`: number of data

**Outputs**
- `J` - `Function`: criterion as a function of `t = log₁₀ λ`
"""
criterion(::LCurve, s, m) = t -> -lcurve_curvature(s, exp10(t))
criterion(::GCV, s, m) = t -> gcv_functional(s, exp10(t), m)
criterion(::BayesEstimator, s, m) = t -> bayes_functional(s, exp10(t), m)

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
    (; γ, β2, δ0) = s
    f = filter_factors(γ, λ)
    ξ = sum(@. γ^2 / (γ^2 + λ)^2 * β2)            # ‖W^{1/2} L u‖²
    ρ = sum(@. (1 - f)^2 * β2) + δ0               # ‖y - Hu‖²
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
    (; γ, β2, δ0, nfree) = s
    f = filter_factors(γ, λ)
    return (sum(@. (1 - f)^2 * β2) + δ0) / (m - nfree - sum(f))^2
end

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
