# Regularization terms R(u) — equivalently, the shape of the prior distribution.

"""
    RegularizationTerm

A regularization term `R(u)`. In the Bayesian reading, it is the (negative log)
generalized Gaussian prior on the unknown.
"""
abstract type RegularizationTerm end

"""
Norm-like term `‖L u‖` applying to a set of rows of the unknown (can be put in [`Groups`](@ref)).
"""
abstract type NormTerm <: RegularizationTerm end

"""
    Lq(q; L = I)

`ℓq` (quasi-)norm regularization term `R(u) = ‖L u‖_q^q = Σᵢ |(L u)ᵢ|^q` - equivalently, a generalized Gaussian prior of shape `q` (Aucejo, JSV 2014). `q = 2` promotes distributed (smooth) sources (Tikhonov), `q ≤ 1` localized (sparse) sources (`q = 1`: LASSO). For a matrix unknown `U`, `L` acts on the rows (reconstruction points: `L U`) and the norm is taken entry-wise.

**Inputs**
- `q` - `Real`: norm (shape) parameter, `0 < q ≤ 2`
- `L` - `AbstractMatrix` or `UniformScaling`: operator acting on the rows of the unknown (spatial smoothing operator, identity by default)

**Outputs**
- `term` - `Lq`: regularization term

**Example**
```julia
sol = solve(prob, Additive(Lq(2.0); λ = GCV())) # Tikhonov
sol = solve(prob, Multiplicative(Lq(1.0)))      # localized sources
D = diff_operator(30, 1)                        # distributed sources: smoothness prior
sol = solve(prob, Multiplicative(Lq(2.0; L = D)))
```

**References**
- M. Aucejo. Structural source identification using a generalized Tikhonov regularization. *Journal of Sound and Vibration*, 333(22):5693–5707, 2014. [doi:10.1016/j.jsv.2014.06.027](https://doi.org/10.1016/j.jsv.2014.06.027)
"""
struct Lq{T<:Real, O} <: NormTerm
    q::T
    L::O
    function Lq(q::T; L = I) where {T<:Real}
        0 < q <= 2 || throw(ArgumentError("q must be in ]0, 2], got $q"))
        check_operator(L)
        return new{float(T), typeof(L)}(q, L)
    end
end

"""
    Lpq(p, q; L = I, Lc = nothing, samples = nothing)

Mixed `ℓp,q` regularization term for matrix unknowns (rows = reconstruction points, columns = frequencies or time samples):

    R(U) = ‖L U Lcᵀ‖_{p,q}^q = Σᵢ (Σⱼ |(L U Lcᵀ)ᵢⱼ|^p)^(q/p)

`L` acts on the rows (space, `Ls` in MSSP 2018) and `Lc` on the columns (frequencies / time samples, `Lf` in MSSP 2018, Eqs. (10)–(15): global operator `kron(Lc, L)` on `vec(U)`), e.g. `Lc = diff_operator(nf, 1; h = Δf)` to promote the continuity of the spectra. Mixed norms are used for space–frequency (Aucejo & De Smet, MSSP 2018) and space–time (Aucejo et al., MSSP 2019) reconstructions, and solved by the IR algorithm of Aucejo & De Smet (MSSP 2020). An operator on the columns couples the samples in the linear systems: the problem is then assembled and solved as a whole with sparse Cholesky factorizations.

For a **vectorized** problem (`u = vec(U)`, see [`space_sample_operator`](@ref) and [`sample_rows`](@ref)), `samples` gives the number of columns of `L u`: the vector `L u` of the group is reshaped (column-major, i.e. points fastest) into a `(length(L u)/samples) × samples` matrix before computing the mixed norm. With `L = space_sample_operator(n, ns; Lc = Ls)`, `samples = size(Ls, 1)`; with `L = I`, `samples = ns`.

**Inputs**
- `p` - `Real`: norm parameter on the columns (spectral/temporal content), `0 < p ≤ 2`
  (`p ≤ 1`: narrow-band or impulsive, `p = 2`: broadband or continuous)
- `q` - `Real`: norm parameter on the rows (spatial distribution), `0 < q ≤ 2` (`q ≤ 1`:   localized, `q = 2`: distributed)
- `L` - `AbstractMatrix` or `UniformScaling`: operator acting on the rows (identity by default), or on `vec(U)` for a vectorized problem
- `Lc` - `Nothing` or `AbstractMatrix`: operator acting on the columns (`ns` columns) for a space–frequency or space–time problem (`nothing`: none)
- `samples` - `Nothing` or `Integer`: number of columns of `L u` for a vectorized problem (`nothing`: matrix unknown); not used with `Lc`

**Outputs**
- `term` - `Lpq`: regularization term

**Example**
```julia
prob = InverseProblem(Hs, Y)                            # space–frequency problem, U: nu × nf
sol = solve(prob, Multiplicative(Lpq(2, 0.5)))          # ℓ2 over the frequencies, ℓ0.5 over the points
Lf = diff_operator(size(Y, 2), 1)                       # smoothness along the frequencies
sol = solve(prob, Multiplicative(Lpq(2, 0.5; Lc = Lf))) # assembled problem
```

**References**
- M. Aucejo, O. De Smet. A space-frequency multiplicative regularization for force reconstruction problems. *Mechanical Systems and Signal Processing*, 104:1–18, 2018. [doi:10.1016/j.ymssp.2017.10.027](https://doi.org/10.1016/j.ymssp.2017.10.027)
- M. Aucejo, O. De Smet, J.-F. Deü. On a space-time regularization for force reconstruction problems. *Mechanical Systems and Signal Processing*, 118:549–567, 2019. [doi:10.1016/j.ymssp.2018.09.002](https://doi.org/10.1016/j.ymssp.2018.09.002)
- M. Aucejo, O. De Smet. A novel algorithm for solving multiplicative mixed-norm regularization problems. *Mechanical Systems and Signal Processing*, 140:106887, 2020. [doi:10.1016/j.ymssp.2020.106887](https://doi.org/10.1016/j.ymssp.2020.106887)
"""
struct Lpq{T<:Real, O, S<:Union{Nothing,Int}, F<:Union{Nothing,AbstractMatrix}} <: NormTerm
    p::T
    q::T
    L::O
    samples::S
    Lc::F
    function Lpq(p::Real, q::Real; L = I, Lc::Union{Nothing,AbstractMatrix} = nothing, samples::Union{Nothing,Integer} = nothing)
        0 < p <= 2 || throw(ArgumentError("p must be in ]0, 2], got $p"))
        0 < q <= 2 || throw(ArgumentError("q must be in ]0, 2], got $q"))
        check_operator(L)
        samples === nothing || samples >= 1 || throw(ArgumentError("samples must be positive"))
        Lc === nothing || samples === nothing || throw(ArgumentError("`Lc` (matrix unknown) and `samples` (vectorized problem) cannot be combined"))
        T = float(promote_type(typeof(p), typeof(q)))
        S = samples === nothing ? nothing : Int(samples)
        return new{T, typeof(L), typeof(S), typeof(Lc)}(p, q, L, S, Lc)
    end
end

"""
    ARD(; L = I)

Automatic Relevance Determination prior of the [`Bayesian`](@ref) formulation: one zero-mean Gaussian prior per component of `v = L u`, each with its own precision `τ_i` estimated from the data.

    p(v_i | τ_i) ∝ exp(-φ τ_i |v_i|²),  τ_i ~ Gamma(1, b), b → 0 (φ = 1/2 real, 1 complex)

`Bayesian(ARD())` is the Relevance Vector Regression (Tipping, JMLR 2001). The prior is Gaussian component-wise, but the precisions of the irrelevant components grow without bound, so that the estimate is sparse. Unlike [`Lq`](@ref), it has no shape parameter and is not available for the additive and multiplicative formulations.

**Inputs**
- `L` - `AbstractMatrix` or `UniformScaling`: operator acting on the rows of the unknown (identity by default)

**Outputs**
- `term` - `ARD`: prior, to be passed to [`Bayesian`](@ref)

**Example**
```julia
sol = solve(prob, Bayesian(ARD()))     # relevance vector regression
sol.hyper.τs                           # prior precision of each component
```

**References**
- M. E. Tipping. Sparse Bayesian learning and the relevance vector machine. *Journal of Machine Learning Research*, 1:211–244, 2001.
"""
struct ARD{O} <: NormTerm
    L::O
    function ARD(; L = I)
        check_operator(L)
        return new{typeof(L)}(L)
    end
end

"""Mixed norm with an operator on the columns (`Lc`)."""
const SampleSmoothedLpq = Lpq{<:Real, <:Any, <:Union{Nothing,Int}, <:AbstractMatrix}

# Does a regularization term contain an operator on the columns (samples)?
has_sample_operator(::NormTerm) = false
has_sample_operator(::SampleSmoothedLpq) = true

# Number of rows of L u for a group of n rows
output_rows(L::UniformScaling, n) = n
output_rows(L::AbstractMatrix, n) = size(L, 1)

# Consistency of the layout of a vectorized mixed norm
check_layout(t::NormTerm, n) = nothing
function check_layout(t::Lpq{<:Any,<:Any,Int}, n)
    m = output_rows(t.L, n)
    m % t.samples == 0 ||
        throw(DimensionMismatch("$m components of L u cannot be reshaped into $(t.samples) samples"))
    return nothing
end

check_operator(::UniformScaling) = nothing
check_operator(L::UniformScaling{Bool}) =
    L.λ ? nothing : throw(ArgumentError("the smoothing operator must not be zero"))
check_operator(::AbstractMatrix) = nothing
check_operator(L) = throw(ArgumentError("the smoothing operator must be a matrix or `I`, got $(typeof(L))"))

"""
    Groups(rows₁ => term₁, rows₂ => term₂, ...)

Group (region-wise) regularization, or local priors (Aucejo & De Smet, MSSP 2016), `R(u) = Σ_g R_g(L_g u_g)`, where `u_g` gathers the rows `rows_g` of the unknown and `L_g` is the operator `L` of `term_g`. The groups must form a partition of the rows.

```julia
Groups(inner => Lq(0.5), boundary => Lq(2.0; L = D₂))
```

**Inputs**
- `rows_g => term_g` - `Pair{<:Any, <:NormTerm}`: row indices of the group and its regularization term (`Lq` or `Lpq`, with its own smoothing operator)

**Outputs**
- `G` - `Groups`: group regularization term

**Example**
```julia
G = Groups(1:10 => Lq(1.0), 11:30 => Lq(2.0; L = diff_operator(20, 1)))
sol = solve(prob, Multiplicative(G))                        # one parameter for all the groups
sol = solve(prob, Multiplicative(G; multiparameter = true)) # one parameter per group
```

**References**
- M. Aucejo, O. De Smet. Bayesian source identification using local priors. *Mechanical Systems and Signal Processing*, 66–67:120–136, 2016. [doi:10.1016/j.ymssp.2015.05.004](https://doi.org/10.1016/j.ymssp.2015.05.004)
"""
struct Groups{T<:Tuple{Vararg{NormTerm}}} <: RegularizationTerm
    rows::Vector{Vector{Int}}
    terms::T
end

Groups(pairs::Pair{<:Any,<:NormTerm}...) =
    Groups([collect(Int, first(p)) for p in pairs], map(last, pairs))

ngroups(G::Groups) = length(G.terms)
has_sample_operator(G::Groups) = any(has_sample_operator, G.terms)

"""ARD prior: an `ARD` term, or groups of `ARD` terms only (element-wise Bayesian model)."""
const ARDPrior = Union{ARD, Groups{<:Tuple{Vararg{ARD}}}}

# Does a regularization term contain an ARD prior?
has_ard(::NormTerm) = false
has_ard(::ARD) = true
has_ard(G::Groups) = any(has_ard, G.terms)

"""
    groups(term, nu)

Normalize any regularization term into a validated [`Groups`](@ref) over `nu` rows, so that the solvers only have to deal with one representation.

**Inputs**
- `term` - `RegularizationTerm`: `Lq`, `Lpq` or `Groups`
- `nu` - `Integer`: number of rows of the unknown

**Outputs**
- `G` - `Groups`: groups forming a partition of `1:nu`, with consistent smoothing operators
"""
groups(t::NormTerm, nu::Integer) = groups(Groups([collect(1:nu)], (t,)), nu)

function groups(G::Groups, nu::Integer)
    seen = falses(nu)
    for rows in G.rows, i in rows
        1 <= i <= nu || throw(ArgumentError("row index $i out of range 1:$nu"))
        seen[i] && throw(ArgumentError("row $i belongs to several groups"))
        seen[i] = true
    end
    all(seen) || throw(ArgumentError("rows $(findall(!, seen)) do not belong to any group"))
    for (rows, t) in zip(G.rows, G.terms)
        t.L isa AbstractMatrix && size(t.L, 2) != length(rows) && throw(DimensionMismatch("operator L with $(size(t.L, 2)) columns for a group of $(length(rows)) rows"))
        check_layout(t, length(rows))
    end
    return G
end

# Same terms, other norm parameters (used by the Bayesian solver). The recursion on the tuple keeps the types of the terms inferable.
with_shape(t::Lq, q) = Lq(q; L = t.L)
with_shapes(::Tuple{}, q, i = 1) = ()
with_shapes(terms::Tuple, q, i = 1) = (with_shape(first(terms), q[i]), with_shapes(Base.tail(terms), q, i + 1)...)
