# Noise covariance ---------------------------------------------------------------------
#
# The noise covariance R is known (up to the scale factor 1/τn of the Bayesian formulation). The data fidelity ‖y - Hu‖²_{R⁻¹} = ‖C⁻¹(y - Hu)‖², with R = C Cᴴ, is handled once for all by whitening: H ← C⁻¹ H, y ← C⁻¹ y. For a diagonal R, C = R^{1/2} is the diagonal of the standard deviations; for a full R (correlated measurement channels), C is the lower Cholesky factor of R, which plays the role of the square root (any factor with C Cᴴ = R whitens the noise, and the triangular one is the cheapest to compute and to apply).

"""
Full noise covariance, stored by its lower Cholesky factors `R = C Cᴴ`: one factor common to all the blocks of `blocksize` consecutive data (measurement points of each sample in `vec(y)`), or one factor per block (one covariance per sample, e.g. per frequency). A covariance of all the data is a single block of size `length(y)`.
"""
struct NoiseCovariance{F<:LowerTriangular}
    factors::Vector{F}
end

blocksize(R::NoiseCovariance) = size(R.factors[1], 1)
block_factor(R::NoiseCovariance, b) = R.factors[length(R.factors) == 1 ? 1 : b]

"""
    noise_model(R, y)

Known noise covariance `R` in the form used for the whitening of the data `y`.

**Inputs**
- `R` - `Nothing`, `UniformScaling`, `Diagonal`, `AbstractVector{<:Real}`, `AbstractMatrix` or
  `AbstractVector{<:AbstractMatrix}`: noise covariance — not provided, `σ²I`, variances of all
  the data (vector of length `length(y)`, matrix of the size of `y`, or diagonal matrix
  `length(y) × length(y)`), or, for matrix data `y` (`ny × ns`), variances of the `ny`
  measurement points common to all the samples (vector of length `ny`, `Diagonal` or diagonal
  matrix `ny × ny`). A non-diagonal (real symmetric or complex Hermitian, positive definite)
  matrix is a full covariance: of the `ny` measurement points, common to all the samples
  (`ny × ny`), or of all the data (`length(y) × length(y)`, in the order of `vec(y)`). A vector
  of `ns` matrices `ny × ny` gives one covariance per sample. A matrix of the size of `y` is
  always read as the variances of all the data, unless it is wrapped in `Symmetric` or
  `Hermitian` (use a vector or a `Diagonal` for per-point variances when `ny = ns`)
- `y` - `AbstractVecOrMat`: measured data

**Outputs**
- `model` - `Nothing`, `Array{<:Real}` or `NoiseCovariance`: `nothing` when `R` is not
  provided or is `I`, the noise variances with the layout of `y` for a diagonal covariance,
  or the Cholesky factors of a full covariance
"""
noise_model(::Nothing, y) = nothing   # R not provided: R = I
noise_model(R::UniformScaling, y) =
    isone(R.λ) ? nothing : check_variances(fill(float(R.λ), size(y)))
noise_model(R::Diagonal, y) = noise_model(R.diag, y)

function noise_model(R::AbstractVector{<:Real}, y)
    length(R) == length(y) && return check_variances(reshape(float.(collect(R)), size(y)))
    y isa AbstractMatrix && length(R) == size(y, 1) &&             # per measurement point
        return check_variances(repeat(float.(collect(R)), 1, size(y, 2)))
    throw(DimensionMismatch("$(length(R)) noise variances for $(length(y)) data"))
end

function noise_model(R::AbstractMatrix, y)
    y isa AbstractMatrix && size(R) == size(y) && return check_variances(float.(R))
    check_covariance_size(R, y)
    isdiag(R) && return noise_model(real.(diag(R)), y)
    return NoiseCovariance([covariance_factor(R, y)])
end

# Symmetric or Hermitian wrapper: always a covariance, even when its size is that of y
function noise_model(R::Union{Symmetric,Hermitian}, y)
    check_covariance_size(R, y)
    return NoiseCovariance([covariance_factor(R, y)])
end

# One covariance of the measurement points per sample
function noise_model(R::AbstractVector{<:AbstractMatrix}, y)
    (y isa AbstractMatrix && length(R) == size(y, 2)) ||
        throw(DimensionMismatch("$(length(R)) noise covariances for $(y isa AbstractMatrix ? size(y, 2) : 1) samples"))
    all(Rj -> size(Rj) == (size(y, 1), size(y, 1)), R) ||
        throw(DimensionMismatch("the noise covariance of each sample must be $(size(y, 1)) × $(size(y, 1))"))
    return NoiseCovariance([covariance_factor(Rj, y) for Rj in R])
end

# Already converted (problems split or vectorized by the resolution strategy)
function noise_model(R::NoiseCovariance, y)
    length(y) % blocksize(R) == 0 && length(R.factors) in (1, length(y) ÷ blocksize(R)) ||
        throw(DimensionMismatch("noise covariance of blocks of size $(blocksize(R)) for $(length(y)) data"))
    return R
end

function check_covariance_size(R, y)
    (size(R) == (length(y), length(y)) || (y isa AbstractMatrix && size(R) == (size(y, 1), size(y, 1)))) ||
        throw(DimensionMismatch("noise covariance of size $(size(R)) for $(length(y)) data"))
    return nothing
end

# Lower Cholesky factor of a full covariance (the square root used for the whitening)
function covariance_factor(R::AbstractMatrix, y)
    eltype(R) <: Complex && eltype(y) <: Real &&
        throw(ArgumentError("a complex noise covariance requires complex data"))
    ishermitian(R) || isapprox(R, R'; rtol = sqrt(eps(real(float(eltype(R)))))) ||
        throw(ArgumentError("the noise covariance R must be symmetric (Hermitian for complex data)"))
    F = cholesky(Hermitian(float.(Matrix(R))); check = false)
    issuccess(F) || throw(ArgumentError("the noise covariance R must be positive definite"))
    return F.L
end

check_variances(σ2) = all(>(0), σ2) ? σ2 : throw(ArgumentError("noise variances must be positive"))

"""
    sample_noise(model, j, ny)

Noise model of sample `j` (column `j` of the data, `ny` measurement points) of a space–frequency problem solved block by block.

**Inputs**
- `model` - `Nothing`, `AbstractMatrix` or `NoiseCovariance`: noise model of the whole problem (see [`noise_model`](@ref))
- `j` - `Integer`: sample index
- `ny` - `Integer`: number of measurement points

**Outputs**
- `model_j` - `Nothing`, `AbstractVector` or `NoiseCovariance`: noise model of sample `j`
"""
sample_noise(::Nothing, j, ny) = nothing
sample_noise(σ2::AbstractMatrix, j, ny) = σ2[:, j]
function sample_noise(R::NoiseCovariance, j, ny)
    blocksize(R) == ny ||
        throw(ArgumentError("a noise covariance correlating the samples (frequencies) couples the problems of a space–frequency problem: give the covariance of the $ny measurement points, common to all the samples or one per sample"))
    return NoiseCovariance([block_factor(R, j)])
end

whiten!(H, y, ::Nothing) = nothing
function whiten!(H, y, σ2)
    s = 1 ./ sqrt.(vec(σ2))
    H .*= s
    y .*= s
    return nothing
end

# H ← C⁻¹ H, y ← C⁻¹ y block by block (blocks of consecutive rows of H and entries of y)
function whiten!(H, y, R::NoiseCovariance)
    m = blocksize(R)
    for b in 1:(length(y) ÷ m)
        rows = (b - 1) * m + 1:b * m
        C = block_factor(R, b)
        ldiv!(C, view(H, rows, :))
        ldiv!(C, view(y, rows))
    end
    return nothing
end
