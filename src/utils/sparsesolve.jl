# Sparse operators -------------------------------------------------------------------------
#
# Assembled problems with a sparse forward operator, e.g. a vectorized space–frequency
# problem (block-diagonal H of size (ny·nf) × (nu·nf)) whose frequencies are coupled by the
# regularization. The weighted Tikhonov systems (Hᴴ H + Lᴴ D L) u = Hᴴ y stay sparse and are
# solved with sparse Cholesky factorizations (CHOLMOD); the symbolic analysis is computed at
# the first solve and reused at the following iterations (same sparsity pattern).
#
# The parameter choice rules based on the SVD (L-curve, GCV, Bayesian estimator) are not
# available; the heuristic initial parameter uses cheap estimates of the extreme eigenvalues
# of Hᴴ H.

"""
Cache of the quantities reused across iterations for a sparse operator.

**Fields**
- `H` - `SparseMatrixCSC`: whitened forward operator
- `y` - `Vector`: whitened data
- `HtH` - `SparseMatrixCSC`: `Hᴴ H`
- `Hty` - `Vector`: `Hᴴ y`
- `nu`, `ns` - `Int`: size of the unknown (`nu × ns`)
"""
struct SparseCache{T, M<:SparseMatrixCSC{T}}
    H::M
    y::Vector{T}
    HtH::SparseMatrixCSC{T,Int}
    Hty::Vector{T}
    nu::Int
    ns::Int
end

sparse_whiten(H, y, ::Nothing) = (H, y)
function sparse_whiten(H, y, σ2)
    s = 1 ./ sqrt.(vec(σ2))
    return Diagonal(s) * H, y .* s
end
# Full covariance: H ← W H with the block-diagonal W = blockdiag(C_b⁻¹), sparse when the blocks are small (covariance of the measurement points); a covariance of all the data makes W, hence the whitened operator, dense
function sparse_whiten(H, y, R::NoiseCovariance)
    nb = length(y) ÷ blocksize(R)
    W = blockdiag([sparse(inv(block_factor(R, b))) for b in 1:nb]...)
    return sparse(W * H), W * y
end

function sparse_cache(H::AbstractSparseMatrix, y::AbstractVecOrMat, nu, ns, noise = nothing)
    T = promote_type(eltype(H), eltype(y), Float64)
    Hc, yc = sparse_whiten(SparseMatrixCSC{T,Int}(H), Vector{T}(vec(y)), noise)
    return SparseCache(Hc, yc, sparse(Hc' * Hc), Hc' * yc, nu, ns)
end

linear_cache(prob::InverseProblem{<:SparseOperator}, R = nothing) =
    sparse_cache(prob.H.H, prob.y, prob.H.nu, prob.H.ns, noise_model(R, prob.y))

Base.eltype(::SparseCache{T}) where {T} = T
ndata(c::SparseCache) = length(c.y)

global_operator(c::SparseCache, S::MatrixSmoothing) =
    c.ns == 1 ? S.L : kron(sparse(I, c.ns, c.ns), S.L)

# Lᴴ diag(d) L as a sparse matrix
sparse_weighted_gram(c::SparseCache, ::IdentitySmoothing, d) = spdiagm(0 => d)
function sparse_weighted_gram(c::SparseCache, S::MatrixSmoothing, d)
    Lg = global_operator(c, S)
    return Lg' * spdiagm(0 => d) * Lg
end

# Hᴴ H + Lᴴ diag(d) L
sparse_system_matrix(c::SparseCache, S, d) = c.HtH + sparse_weighted_gram(c, S, d)

"""
Linear system of a sparse operator. The sparsity pattern of `A = Hᴴ H + Lᴴ D L` does not depend on the weights: it is computed once, with the position in `A` of each term of `Lᴴ D L`, so that `A` is updated in place at each iteration and the symbolic analysis of its Cholesky factorization is reused.

**Fields**
- `c` - `SparseCache`: linear cache of the whitened problem
- `S` - `SmoothingOperator`: smoothing operator
- `Lt` - `SparseMatrixCSC`: transpose of the global smoothing operator (columns of `Lt` = rows of `L`)
- `A` - `SparseMatrixCSC`: system matrix
- `G` - `Vector`: values of `Hᴴ H` on the pattern of `A`
- `pos` - `Vector{Int}`: position in `nonzeros(A)` of the products `conj(Lᵢⱼ) Lᵢₖ`, in the order of the loops of `assemble_sparse!`
- `F` - `Base.RefValue`: sparse Cholesky factorization (`nothing` before the first solve)
- `x` - `Vector`: solution `vec(U)`
- `r` - `Vector`: residual `y - H vec(U)`
"""
struct SparseSystem{C<:SparseCache, S<:SmoothingOperator, T, TL, F}
    c::C
    S::S
    Lt::SparseMatrixCSC{TL,Int}
    A::SparseMatrixCSC{T,Int}
    G::Vector{T}
    pos::Vector{Int}
    F::Base.RefValue{Union{Nothing,F}}
    x::Vector{T}
    r::Vector{T}
end

transposed_operator(c::SparseCache, ::IdentitySmoothing) = sparse(1.0I, size(c.H, 2), size(c.H, 2))
transposed_operator(c::SparseCache, S::MatrixSmoothing) = SparseMatrixCSC{eltype(S.L),Int}(sparse(transpose(global_operator(c, S))))

# Position of the entry (i, j) in the nonzeros of A
function nonzero_position(A::SparseMatrixCSC, i, j)
    rng = nzrange(A, j)
    return first(rng) - 1 + searchsortedfirst(view(rowvals(A), rng), i)
end

# Matrix of ones on the pattern of M: the sum and product of such matrices have no cancellation, hence no missing entry
pattern(M::SparseMatrixCSC) = SparseMatrixCSC(size(M)..., SparseArrays.getcolptr(M), rowvals(M), ones(length(rowvals(M))))

function linear_system(c::SparseCache{T}, S::SmoothingOperator) where {T}
    Lt = transposed_operator(c, S)
    P = pattern(Lt)
    A = SparseMatrixCSC{T,Int}(pattern(c.HtH) + P * P')
    G = zeros(T, length(nonzeros(A)))
    for j in axes(c.HtH, 2), k in nzrange(c.HtH, j)
        G[nonzero_position(A, rowvals(c.HtH)[k], j)] = nonzeros(c.HtH)[k]
    end
    rv = rowvals(Lt)
    pos = [nonzero_position(A, rv[j], rv[k]) for i in axes(Lt, 2) for k in nzrange(Lt, i) for j in nzrange(Lt, i)]
    F = SparseArrays.CHOLMOD.Factor{T,Int}
    return SparseSystem(c, S, Lt, A, G, pos, Ref{Union{Nothing,F}}(nothing),
                        Vector{T}(undef, size(c.H, 2)), Vector{T}(undef, size(c.H, 1)))
end

# A = Hᴴ H + Lᴴ diag(d) L, in place
function assemble_sparse!(sys::SparseSystem, d)
    Lt, pos = sys.Lt, sys.pos
    a, nz = nonzeros(sys.A), nonzeros(Lt)
    copyto!(a, sys.G)
    p = 0
    for i in axes(Lt, 2)
        rng = nzrange(Lt, i)
        for k in rng, j in rng
            p += 1
            a[pos[p]] += conj(nz[j]) * d[i] * nz[k]
        end
    end
    return sys.A
end

# Numeric factorization, reusing the symbolic analysis of the first call; sparse LU when A is numerically indefinite (see `hermitian_ldiv!`)
function sparse_factor!(sys::SparseSystem, A)
    F = sys.F[]
    if F === nothing
        F = cholesky(Hermitian(A); check = false)
        sys.F[] = F
    else
        cholesky!(F, Hermitian(A); check = false)
    end
    return issuccess(F) ? F : lu(A)
end

function weighted_solve!(U, sys::SparseSystem, D::AbstractMatrix{<:Real})
    F = sparse_factor!(sys, assemble_sparse!(sys, vec(D)))
    sys.x .= F \ sys.c.Hty
    copyto!(U, sys.x)
    return U
end

function residual_norm2!(sys::SparseSystem, U)
    r = copyto!(sys.r, sys.c.y)
    mul!(r, sys.c.H, vec(U), -1, 1)
    return sum(abs2, r)
end

residual_norm2(c::SparseCache, U) = sum(abs2, c.y - c.H * vec(U))
marginal_quadratic(c::SparseCache, U) = real(dot(c.y, c.y - c.H * vec(U)))

spectrum(c::SparseCache, S::SmoothingOperator, W::AbstractMatrix{<:Real}) =
    throw(ArgumentError("the parameter choice rules (L-curve, GCV, discrepancy principle…) need the SVD of H, which is not available for sparse operators: use a fixed λ, the multiplicative or Bayesian formulations, and `init = Heuristic()` or a number"))

"""
    normest(apply, apply_adjoint, x0; tol = 1e-6, maxiter = 100)

Estimate of the 2-norm of a linear operator `M` by the power method on `Mᴴ M` (as `normest`).

**Inputs**
- `apply` - `Function`: `x ↦ M x`
- `apply_adjoint` - `Function`: `x ↦ Mᴴ x`
- `x0` - `AbstractVector`: starting vector
- `tol` - `Real`: tolerance on the relative variation of the estimate
- `maxiter` - `Integer`: maximum number of iterations

**Outputs**
- `ν` - `Real`: estimate of `‖M‖₂` (lower bound)
"""
function normest(apply, apply_adjoint, x0; tol = 1e-6, maxiter = 100)
    ν = norm(x0)
    iszero(ν) && return ν
    x = x0 / ν
    ν0 = zero(ν)
    for _ in 1:maxiter
        abs(ν - ν0) <= tol * ν && break
        ν0 = ν
        Mx = apply(x)
        iszero(norm(Mx)) && (Mx = rand(eltype(Mx), length(Mx)))
        x = apply_adjoint(Mx)
        ν = norm(x) / norm(Mx)
        x ./= norm(x)
    end
    return ν
end

"""
    condest(A)

Estimate of the 2-norm condition number `‖A‖₂ ‖A⁻¹‖₂` of a square sparse matrix (as `condest(A, p = 2)`): both norms are estimated by the power method ([`normest`](@ref)), the inverse being applied through a sparse LU factorization.

**Inputs**
- `A` - `AbstractSparseMatrix`: square matrix

**Outputs**
- `κ` - `Real`: estimate of `cond₂(A)` (`Inf` if `A` is singular)
"""
function condest(A::AbstractSparseMatrix)
    n = LinearAlgebra.checksquare(A)
    n == 0 && return 0.0
    F = lu(A; check = false)
    issuccess(F) || return Inf
    x0 = vec(sum(abs, A; dims = 1))
    Anorm = normest(x -> A * x, x -> A' * x, x0)
    Ainvnorm = normest(x -> F \ x, x -> F' \ x, x0)
    return Anorm * Ainvnorm
end

"""
    select_parameter(::Heuristic, cache::SparseCache, L, W)

Heuristic initial parameter for a sparse operator (MSSP 2017, MSSP 2018 Eqs. (26)–(27)):
geometric mean of `s_max = ‖A‖₂` and `s_min = 1 / ‖A⁻¹‖₂`, the extreme eigenvalues of

* `A = (H L⁻¹)ᴴ (H L⁻¹)` for a square invertible smoothing operator `L` — `A` and `A⁻¹ = L (Hᴴ H)⁻¹ Lᴴ`
  are applied as operators (LU factorizations), not assembled;
* `A = Hᴴ H` for `L = I`, or for a rectangular / singular `L` (no standard form).

Both norms are estimated by the power method ([`normest`](@ref), as `condest` in norm 2);
`s_min = 0` if `Hᴴ H` is singular. The weights are not taken into account.

**Inputs**
- `cache` - `SparseCache`: linear cache of the whitened problem
- `L` - `SmoothingOperator`: smoothing operator
- `W` - `AbstractMatrix{<:Real}`: weights (not used)

**Outputs**
- `α0` - `Real`: initial regularization parameter

**References**
- M. Aucejo, O. De Smet. A multiplicative regularization for force reconstruction. *Mechanical Systems and Signal Processing*, 85:730–745, 2017. [doi:10.1016/j.ymssp.2016.09.011](https://doi.org/10.1016/j.ymssp.2016.09.011)
- M. Aucejo, O. De Smet. A space-frequency multiplicative regularization for force reconstruction problems. *Mechanical Systems and Signal Processing*, 104:1–18, 2018. [doi:10.1016/j.ymssp.2017.10.027](https://doi.org/10.1016/j.ymssp.2017.10.027)
"""
function select_parameter(::Heuristic, c::SparseCache, L::SmoothingOperator, W::AbstractMatrix{<:Real})
    apply_A, apply_Ainv, x0 = heuristic_operators(c, L)
    smax = normest(apply_A, apply_A, x0)
    smin = apply_Ainv === nothing ? 0.0 : 1 / normest(apply_Ainv, apply_Ainv, x0)
    return sqrt(smax * max(smin, smax * 16eps()))
end

# A = Hᴴ H and A⁻¹ (nothing if Hᴴ H is singular), as Hermitian operators, and starting vector
function heuristic_operators(c::SparseCache, ::SmoothingOperator)
    A = c.HtH
    F = lu(A; check = false)
    Ainv = issuccess(F) ? (x -> F \ x) : nothing
    return (x -> A * x), Ainv, vec(sum(abs, A; dims = 1))
end

# A = (H L⁻¹)ᴴ (H L⁻¹), A⁻¹ = L (Hᴴ H)⁻¹ Lᴴ
function heuristic_operators(c::SparseCache, S::InvertibleSmoothing)
    Lg = global_operator(c, S)
    F = lu(c.HtH; check = false)
    apply_A(x) = smoothing_ldiv_adjoint(S, c.HtH * smoothing_ldiv(S, x, c.nu), c.nu)
    Ainv = issuccess(F) ? (x -> Lg * (F \ (Lg' * x))) : nothing
    return apply_A, Ainv, ones(real(eltype(c)), size(c.HtH, 1))
end
