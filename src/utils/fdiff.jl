# Finite-difference smoothing operators ------------------------------------------------------
#
# Helpers building the smoothing operators L of the regularization terms, e.g.
#     Lq(2.0; L = diff_operator(n, 1))                 # first derivative of a 1D field
#     Lq(2.0; L = diff_operator(coords[rows, :], 2))   # ∂/∂y on the points of a group
# The operators act on the reconstruction points given as columns, in the order of the
# unknown (or of the rows of a group).

"""
    fd_weights(h, npts, order)

Finite-difference weights on a uniform grid (port of `ufdwt`, G. von Winckel). Each row contains the weights of one stencil of `npts` consecutive points: row `r` approximates the derivative at the `r`-th point of the stencil (row 1: forward scheme, last row: backward scheme, middle row: centered scheme when `npts` is odd).

**Inputs**
- `h` - `Real`: grid spacing
- `npts` - `Integer`: number of points of the scheme
- `order` - `Integer`: order of the derivative, `order < npts`

**Outputs**
- `W` - `Matrix{Float64}`: `npts × npts` weight matrix

**Example**
```julia
W = fd_weights(0.1, 3, 1) # 3-point schemes of the first derivative, h = 0.1
W[2, :]                   # centered scheme: [-5.0, 0.0, 5.0]
```
"""
function fd_weights(h::Real, npts::Integer, order::Integer)
    0 <= order < npts || throw(ArgumentError("the order of the derivative must be in [0, npts - 1]"))
    p = npts - 1
    W = zeros(npts, npts)
    rhs = zeros(npts)
    rhs[order + 1] = 1
    for r in 1:npts
        offsets = ((1 - r):(p + 1 - r)) .* h                    # stencil seen from its r-th point
        M = [x^a / factorial(a) for a in 0:p, x in offsets]     # Taylor expansion matrix
        W[r, :] = M \ rhs
    end
    return W
end

default_npts(order) = isodd(order + 1) ? order + 1 : order + 2 # smallest odd number of points

"""
    diff_operator(n, order; npts = default, h = 1.0)

Finite-difference operator of a 1D uniform grid of `n` points (port of `Dx_1D`).

* minimal scheme (`npts = order + 1`): `(n - order) × n` matrix, one stencil of `npts` consecutive points per row, without boundary rows (forward differences for `order = 1`, second differences of the interior points for `order = 2`);
* centered scheme (`npts` odd, `npts > order + 1`): `n × n` matrix, the first and last points use off-centered stencils of the same size.

**Inputs**
- `n` - `Integer`: number of points
- `order` - `Integer`: order of the derivative (`0` gives the identity)
- `npts` - `Integer`: number of points of the scheme — by default the smallest odd number
  of points (`3` for `order = 1`: centered `n × n`; `3` for `order = 2`: minimal
  `(n - 2) × n`)
- `h` - `Real`: grid spacing

**Outputs**
- `L` - `SparseMatrixCSC{Float64}`: finite-difference operator

**Example**
```julia
D1 = diff_operator(50, 1; h = 0.02) # centered first derivative, 50 × 50
D2 = diff_operator(50, 2)           # second differences of the interior points, 48 × 50
D4 = diff_operator(50, 2; npts = 5) # centered 5-point second derivative, 50 × 50
```
"""
function diff_operator(n::Integer, order::Integer; npts::Integer = default_npts(order), h::Real = 1.0)
    order == 0 && return sparse(1.0I, n, n)
    npts > order || throw(ArgumentError("npts must be greater than the order of the derivative"))
    npts - order == 1 || isodd(npts) || throw(ArgumentError("npts must be odd for a centered scheme (npts > order + 1)"))
    n >= npts || throw(ArgumentError("$n points are not enough for a $npts-point scheme"))
    W = fd_weights(h, npts, order)
    Is, Js, Vs = Int[], Int[], Float64[]
    if npts - order == 1                                       # minimal scheme
        for i in 1:(n - order), k in 1:npts
            push!(Is, i); push!(Js, i + k - 1); push!(Vs, W[1, k])
        end
        return sparse(Is, Js, Vs, n - order, n)
    end
    c = (npts + 1) ÷ 2                                         # centered scheme
    for i in 1:n
        r, first = i < c ? (i, 1) :                             # left boundary
                   i > n - c + 1 ? (npts - (n - i), n - npts + 1) :   # right boundary
                   (c, i - c + 1)                               # interior
        for k in 1:npts
            push!(Is, i); push!(Js, first + k - 1); push!(Vs, W[r, k])
        end
    end
    return sparse(Is, Js, Vs, n, n)
end

"""
    diff_operator(coords, dir; order = 1, npts = default, atol = 1e-6 × extent)

Finite-difference operator along the direction `dir` of a structured point cloud (2D or 3D
mesh, e.g. the reconstruction points of a group). The points are gathered in grid lines
along `dir` (same other coordinates, within `atol`); the 1D operator is applied along each
line, with its own spacing, which must be uniform.

**Inputs**
- `coords` - `AbstractMatrix{<:Real}`: `n × d` coordinates of the points, in the order of the
  unknown (or of the rows of a group)
- `dir` - `Integer`: direction of the derivative (`1`: x, `2`: y, `3`: z)
- `order` - `Integer`: order of the derivative
- `npts` - `Integer`: number of points of the scheme (see [`diff_operator(n, order)`](@ref))
- `atol` - `Real`: tolerance used to identify the grid lines and check the uniform spacing

**Outputs**
- `L` - `SparseMatrixCSC{Float64}`: finite-difference operator — `n × n` for a centered
  scheme (row `i`: derivative at point `i`), `(n - order × nlines) × n` for a minimal scheme
  (`npts = order + 1`)

**Example**
```julia
xs, ys = range(0, 1, length = 5), range(0, 0.5, length = 3)
coords = [repeat(xs, 3) repeat(ys, inner = 5)] # 15 points of a 5 × 3 grid
Dx = diff_operator(coords, 1)                  # first derivative along x, 15 × 15
Dyy = diff_operator(coords, 2; order = 2)      # second differences along y, 5 × 15
```
"""
function diff_operator(coords::AbstractMatrix{<:Real}, dir::Integer; order::Integer = 1,
                       npts::Integer = default_npts(order),
                       atol::Real = 1e-6 * maximum(x -> -(reverse(extrema(x))...), eachcol(coords)))
    n, d = size(coords)
    1 <= dir <= d || throw(ArgumentError("direction $dir out of range 1:$d"))
    others = [k for k in 1:d if k != dir]
    lines = Dict{Vector{Int},Vector{Int}}()
    for i in 1:n
        push!(get!(lines, [round(Int, coords[i, k] / atol) for k in others], Int[]), i)
    end
    centered = npts - order > 1
    Is, Js, Vs = Int[], Int[], Float64[]
    offset = 0
    for key in sort!(collect(keys(lines)))
        idx = sort(lines[key]; by = i -> coords[i, dir])
        x = coords[idx, dir]
        steps = diff(x)
        h = sum(steps) / length(steps)
        all(s -> abs(s - h) <= atol, steps) ||
            throw(ArgumentError("non-uniform spacing along direction $dir on a grid line"))
        Ld = diff_operator(length(idx), order; npts, h)
        for (r, k, v) in zip(findnz(Ld)...)
            push!(Is, centered ? idx[r] : offset + r); push!(Js, idx[k]); push!(Vs, v)
        end
        offset += size(Ld, 1)
    end
    return sparse(Is, Js, Vs, centered ? n : offset, n)
end

# Space–frequency / space–time operators (vectorized problems) --------------------------------
#
# For a vectorized problem, the unknown is u = vec(U), U being the nu × ns matrix of the field
# (rows: reconstruction points, columns: frequencies or time samples), so that
# u[i + (j - 1) nu] = U[i, j]. With this ordering,
#     kron(Lc, L) * vec(U) = vec(L * U * transpose(Lc)).

to_operator(L::UniformScaling, n) = sparse(L, n, n)
to_operator(L::AbstractMatrix, n) =
    size(L, 2) == n ? sparse(L) : throw(DimensionMismatch("operator with $(size(L, 2)) columns for a dimension $n"))

"""
    space_sample_operator(nu, ns; L = I, Lc = I)

Operator of a vectorized space–frequency or space–time problem, acting on `u = vec(U)` (`U`: `nu × ns`, rows = reconstruction points, columns = frequencies or time samples):

    L = kron(Lc, L),  L * vec(U) = vec(L * U * transpose(Lc))

* `Lc = Lf`, `L = I`: smoothing along the frequencies / time samples at each point (e.g. `Lf = diff_operator(ns, 1; h = Δf)`);
* `Lc = I`, `L = Lx`: spatial smoothing at each frequency / time sample;
* both: product of the two operators (mixed derivative, MSSP 2018 Eq. (15)). For a sum of penalties, stack the operators: `[space_sample_operator(nu, ns; Lc = Lf); space_sample_operator(nu, ns; L = Lx)]`.

**Inputs**
- `nu` - `Integer`: number of reconstruction points (rows of `U`)
- `ns` - `Integer`: number of frequencies or time samples (columns of `U`)
- `L` - `AbstractMatrix` or `UniformScaling`: operator acting on the rows (`nu` columns)
- `Lc` - `AbstractMatrix` or `UniformScaling`: operator acting on the columns (`ns` columns)

**Outputs**
- `L` - `SparseMatrixCSC`: operator of size `(size(Lc, 1)·size(L, 1)) × (ns·nu)`

**Example**
```julia
nu, ns = 30, 50
U = randn(nu, ns)
Lf = diff_operator(ns, 1)
L = space_sample_operator(nu, ns; Lc = Lf) # derivative along the frequencies at each point
L * vec(U) ≈ vec(U * transpose(Lf))        # true
```

**References**
- M. Aucejo, O. De Smet. A space-frequency multiplicative regularization for force reconstruction problems. *Mechanical Systems and Signal Processing*, 104:1–18, 2018. [doi:10.1016/j.ymssp.2017.10.027](https://doi.org/10.1016/j.ymssp.2017.10.027)
"""
space_sample_operator(nu::Integer, ns::Integer; L = I, Lc = I) = kron(to_operator(Lc, ns), to_operator(L, nu))

"""
    sample_rows(rows, nu, ns)

Indices, in a vectorized problem `u = vec(U)` (`U`: `nu × ns`), of the points `rows` at all the frequencies or time samples (port of `define_group_mixed`). The points vary fastest, so that `space_sample_operator(length(rows), ns; …)` is the smoothing operator of the group.

**Inputs**
- `rows` - `AbstractVector{<:Integer}`: reconstruction points of the group
- `nu` - `Integer`: number of reconstruction points
- `ns` - `Integer`: number of frequencies or time samples

**Outputs**
- `idx` - `Vector{Int}`: indices `rows[k] + (j - 1) nu`, `k` fastest, `j = 1:ns`

**Example**
```julia
nu, ns = 30, 50
idx = sample_rows(1:10, nu, ns) # points 1:10 at the 50 frequencies, in vec(U)
Lg = space_sample_operator(10, ns; Lc = diff_operator(ns, 1))
G = Groups(idx => Lq(1.0; L = Lg), setdiff(1:nu * ns, idx) => Lq(2.0))
H = blockdiag(sparse.(Hs)...)   # assembled space–frequency operator (SparseArrays)
sol = solve(InverseProblem(H, vec(Y)), Multiplicative(G))
```
"""
sample_rows(rows::AbstractVector{<:Integer}, nu::Integer, ns::Integer) = vec([r + (j - 1) * nu for r in rows, j in 1:ns])
