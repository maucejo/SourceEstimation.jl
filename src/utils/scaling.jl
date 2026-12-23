# Normalized units of the Bayesian solvers ---------------------------------------------------------
#
# The hyperpriors of the Bayesian model (Gamma laws of rate b → 0 on the precisions, `bayes.jl`) have a dimension: a fixed b is negligible or dominant depending on the units of the data and of the unknown (‖y - Hu‖² ≪ b for small signals, |vᵢ|² ≪ b for the element-wise precisions), and the full conditional of a shape q_g given τs_g depends on the unit of u, the dimension of τs_g being that of |u|^(-q_g). The Bayesian problems are therefore solved in normalized units,
#
#     y = s_y y′,   u = s_u u′,   H = (s_y / s_u) H′,
#
# s_y being the root mean square of the whitened data and s_u = s_y / s_H, s_H the root mean square of the norms of the columns of H: the solution is then equivariant (y → a y gives u → a u, whatever the units of H). The quantities of the original problem follow from
#
#     τn = τn′ / s_y²,   τs_g = τs_g′ / s_u^(q_g),   λ = τs / τn,   D = D′ s_y² / s_u²,
#
# D being the weights of the quadratic form ‖y - Hu‖² + ‖D^{1/2} L u‖².

"""
Scales of the normalized problem.

**Fields**
- `u` - `Float64`: scale of the unknown
- `y` - `Float64`: scale of the (whitened) data
"""
struct Normalization
    u::Float64
    y::Float64
end

cache_blocks(c) = (c,)
cache_blocks(c::BlockCache) = c.blocks

"""
    normalization(cache, τs)

Scales of the normalized problem (dispatch on the specification of the signal precisions). The unit of the unknown is kept (`s_u = 1`) when the signal precisions are fixed by the user: they are given in that unit, and their dimension changes with the shapes when these are estimated.

**Inputs**
- `cache` - `DenseCache`, `SparseCache` or `BlockCache`: linear cache of the whitened problem
- `τs` - `Estimated`, `Real` or `AbstractVector{<:Real}`: signal precisions of the formulation

**Outputs**
- `s` - `Normalization`: scales (1 for zero data or a zero operator)
"""
function normalization(c, ::Estimated)
    sy = data_scale(c)
    sH = sqrt(sum(b -> sum(abs2, b.H), cache_blocks(c)) / sum(b -> size(b.H, 2), cache_blocks(c)))
    return Normalization(sH > 0 ? sy / sH : 1.0, sy)
end
normalization(c, ::Union{Real,AbstractVector{<:Real}}) = Normalization(1.0, data_scale(c))

function data_scale(c)
    sy = sqrt(sum(b -> sum(abs2, b.y), cache_blocks(c)) / ndata(c))
    return sy > 0 ? Float64(sy) : 1.0
end

"""
    normalize_cache(cache, s)

Linear cache of the normalized problem: `H s_u / s_y`, `y / s_y` (the input is not modified).

**Inputs**
- `cache` - `DenseCache`, `SparseCache` or `BlockCache`: linear cache of the whitened problem
- `s` - `Normalization`: scales

**Outputs**
- `c` - linear cache of the same type
"""
function normalize_cache(c::DenseCache, s::Normalization)
    h = s.u / s.y
    return DenseCache(h .* c.H, c.y ./ s.y, scaled_gram(c.HtH, h^2), c.Hty .* (h / s.y), c.nu, c.ns)
end
normalize_cache(c::SparseCache, s::Normalization) =
    SparseCache(c.H * (s.u / s.y), c.y ./ s.y, c.HtH * (s.u / s.y)^2, c.Hty .* (s.u / s.y^2), c.nu, c.ns)
normalize_cache(c::BlockCache, s::Normalization) =
    BlockCache([normalize_cache(b, s) for b in c.blocks], c.nu, c.ns)

scaled_gram(::Nothing, a) = nothing
scaled_gram(G::Matrix, a) = a .* G

# Original → normalized units
normalized_noise(::Estimated, s::Normalization) = Estimated()
normalized_noise(τn::Real, s::Normalization) = τn * s.y^2
# Parameter of ‖y - Hu‖² + λ ‖L u‖_q^q
normalized_parameter(λ::Real, s::Normalization, q = 2) = λ * s.u^q / s.y^2
normalized_parameter(rule, s::Normalization, q = 2) = rule               # parameter choice rule, default
# Rules using the noise level: variance of the whitened noise in normalized units
normalized_parameter(rule::Discrepancy, s::Normalization, q = 2) = Discrepancy(rule.τ, rule.σ2 / s.y^2)
normalized_parameter(rule::UPRE, s::Normalization, q = 2) = UPRE(rule.σ2 / s.y^2)
normalized_unknown(U, s::Normalization) = U ./ s.u

# Normalized → original units
physical_unknown(U, s::Normalization) = s.u .* U
physical_noise(::Estimated, τn, s::Normalization) = τn ./ s.y^2
physical_noise(τspec::Real, τn::Real, s::Normalization) = float(τspec)      # fixed: value given by the user, without rounding
physical_noise(τspec::Real, τn::AbstractVector, s::Normalization) = fill(float(τspec), length(τn))
physical_signal(τs, q, s::Normalization) = τs ./ s.u .^ q
physical_weights(D, s::Normalization) = D .* (s.y / s.u)^2
