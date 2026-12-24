# Trace of the iterations (keyword `trace` of `solve`) and weights of the last one ------------------------------------------
#
# The recorder is chosen by dispatch: `NoTrace()` (default) compiles to nothing. The quantities of iteration k are those of the iterate obtained at the end of the iteration (residual, penalties) and the parameters used to compute it (λ, τn, τs, q). The MAP and element-wise algorithms work in normalized units: `solver_trace` converts the records to the units of the problem.

"""
    SolverTrace

Quantities recorded at each iteration of an algorithm when `solve` is called with `trace = true` (field `trace` of the [`InverseSolution`](@ref)). See [`convergenceplot`](@ref). The weights of the last iteration are in the field `weights` of the solution ([`SolverWeights`](@ref)).

**Fields**
- `misfit` - `Vector{Float64}`: squared residual `‖y - Hu‖²_{R⁻¹}` at the end of each iteration
- `penalty` - `Matrix{Float64}`: regularization terms `R_g(L_g u_g)` of the groups (rows) at the end of each iteration (columns); `‖L_g u_g‖²` for an `ARD` prior
- `λ` - `Matrix{Float64}`: regularization parameter(s) used at each iteration (columns): a single row for a common parameter, one row per group otherwise; for an `ARD` prior, minimum, median and maximum of the element-wise parameters
- `τn` - `Vector{Float64}`: noise precision (Bayesian formulation only, empty otherwise)
- `τs` - `Matrix{Float64}`: signal precisions (Bayesian formulation only), with the same rows as `λ`
- `q` - `Matrix{Float64}`: shape parameters of the groups (Bayesian formulation with `Lq` terms only)

**Example**
```julia
sol = solve(prob, Multiplicative(Lq(1.0)); trace = true)
sol.trace.λ       # adaptive regularization parameter at each iteration
sol.trace.misfit  # squared residual
```
"""
struct SolverTrace{G}
    misfit::Vector{Float64}
    penalty::Matrix{Float64}
    λ::Matrix{Float64}
    τn::Vector{Float64}
    τs::Matrix{Float64}
    q::Matrix{Float64}
    reg::G                   # assembled regularization (operator L and groups)
end

Base.show(io::IO, t::SolverTrace) = print(io, "SolverTrace of $(length(t.misfit)) iteration(s), $(ngroups(t.reg)) group(s)")

abstract type Recorder end
struct NoTrace <: Recorder end
struct TraceRecorder <: Recorder
    misfit::Vector{Float64}
    penalty::Vector{Vector{Float64}}
    λ::Vector{Vector{Float64}}
    τn::Vector{Float64}
    τs::Vector{Vector{Float64}}
    q::Vector{Vector{Float64}}
end
TraceRecorder() = TraceRecorder(Float64[], Vector{Float64}[], Vector{Float64}[], Float64[], Vector{Float64}[], Vector{Float64}[])

recorder(trace::Bool) = trace ? TraceRecorder() : NoTrace()

record!(::NoTrace, sys, reg, U, λ, τn = nothing, τs = nothing, q = nothing) = nothing
function record!(rec::TraceRecorder, sys, reg, U, λ, τn = nothing, τs = nothing, q = nothing)
    push!(rec.misfit, residual_norm2!(sys, U))
    V = apply(reg.L, U)
    push!(rec.penalty, [group_penalty(t, view(V, rows, :)) for (t, rows) in zip(reg.terms, reg.rows)])
    push!(rec.λ, recorded(λ))
    τn === nothing || push!(rec.τn, τn)
    τs === nothing || push!(rec.τs, recorded(τs))
    q === nothing || push!(rec.q, copy(q))
    return nothing
end

group_penalty(t, V) = penalty(t, V)
group_penalty(::ARD, V) = sum(abs2, V)

recorded(x::Real) = [Float64(x)]
recorded(x::AbstractVector) = Vector{Float64}(x)
recorded(x::AbstractMatrix) = [minimum(x), median(vec(x)), maximum(x)]   # element-wise parameters

columns(x::Vector{Vector{Float64}}) = isempty(x) ? zeros(0, 0) : reduce(hcat, x)

"""
    solver_trace(recorder, reg[, s])

Trace of the iterations in the units of the problem.

**Inputs**
- `recorder` - `NoTrace` or `TraceRecorder`: records of the algorithm
- `reg` - `Regularization`: assembled regularization
- `s` - `Normalization`: scales of the normalized problem (Bayesian solvers)

**Outputs**
- `trace` - `Nothing` or `SolverTrace`
"""
solver_trace(::NoTrace, args...) = nothing
solver_trace(rec::TraceRecorder, reg) =
    SolverTrace(rec.misfit, columns(rec.penalty), columns(rec.λ), rec.τn, columns(rec.τs), columns(rec.q), reg)

function solver_trace(rec::TraceRecorder, reg, s::Normalization)
    t = solver_trace(rec, reg)
    qs = isempty(t.q) ? 2.0 : t.q                          # exponent of each group at each iteration (2: ARD)
    return SolverTrace(t.misfit .* s.y^2, t.penalty .* s.u .^ qs, t.λ .* s.y^2 ./ s.u .^ qs, t.τn ./ s.y^2, physical_signal(t.τs, qs, s), t.q, reg)
end

# Weights of the last iteration ------------------------------------------------------------------

"""
    SolverWeights

Weights of the last iteration of an algorithm (field `weights` of the [`InverseSolution`](@ref)). The solution is that of the quadratic problem `min ‖y - Hu‖²_{R⁻¹} + ‖D^{1/2} L u‖²`: in the Bayesian point of view, each component `vᵢ` of `L u` has the Gaussian prior `N(0, 1/(τs Wᵢ))` (`τn D = τs W`), equivalent to the prior of the formulation at the solution. See [`prior_precision`](@ref), [`prior_analysis`](@ref), [`filter_analysis`](@ref) and [`parameter_analysis`](@ref).

**Fields**
- `W` - `Matrix{Float64}`: weights, with the layout of `L u` (vectorized for an assembled problem): `|v|^(q-2)` for real data and `(q/2)|v|^(q-2)` for complex data for an `Lq` term, up to the damping near zero; ones for an `ARD` prior, whose parameters are element-wise
- `λ` - `Vector{Float64}` or `Matrix{Float64}`: regularization parameters `sol.λ = τs/τn`, one per group (repeated if the parameter is common to all of them) or element-wise for an `ARD` prior

The property `D` is the matrix `D = λ W`, computed at each access.

**Example**
```julia
sol = solve(prob, Multiplicative(Lq(1.0)))
sol.weights.W                                    # small where the source is, large elsewhere
1 ./ sqrt.(sol.hyper.τs .* sol.weights.W)        # standard deviations of the equivalent Gaussian prior
```
"""
struct SolverWeights{T<:VecOrMat{Float64},G}
    W::Matrix{Float64}
    λ::T
    reg::G                   # assembled regularization (operator L and groups)
end

# D is not stored: it only differs from W by the regularization parameters
Base.getproperty(w::SolverWeights, name::Symbol) =
    name === :D ? scale_weights!(similar(w.W), w.W, w.λ, w.reg) : getfield(w, name)
Base.propertynames(::SolverWeights) = (:W, :λ, :D, :reg)

Base.show(io::IO, w::SolverWeights) = print(io, "SolverWeights of size $(size(w.W, 1)) × $(size(w.W, 2)), $(ngroups(w.reg)) group(s)")

solver_weights(reg, W, λ::Real) = solver_weights(reg, W, fill(λ, ngroups(reg)))
solver_weights(reg, W, λ::AbstractVecOrMat) = SolverWeights(Matrix{Float64}(W), Array{Float64}(λ), reg)
# From normalized units, W ∝ |v|^(q - 2) with the shapes q of the groups
function solver_weights(reg, W, λ, q, s::Normalization)
    w = solver_weights(reg, W, λ)
    for (g, rows) in enumerate(reg.rows)
        w.W[rows, :] .*= s.u^(q[g] - 2)
    end
    return w
end
