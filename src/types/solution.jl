"""
    InverseSolution

Result of [`solve`](@ref). See [`posterior_std`](@ref), [`posterior_covariance`](@ref), [`posterior_samples`](@ref) and [`credible_interval`](@ref) for the posterior uncertainty.

**Fields**
- `u` - `AbstractVector` or `AbstractMatrix`: reconstructed unknown (vector, or `nu × ns` matrix, with the layout of the problem)
- `λ` - `Real` or `Vector{<:Real}`: final regularization parameter(s) — always `τs_g / τn`: fixed or selected by a rule for the additive formulation, adaptive for the multiplicative ones, ratio of the estimated precisions for the Bayesian one (problem `½‖y - Hu‖²_R + Σ_g (λ_g/q_g)‖L_g u_g‖_q^q` for real data, `‖y - Hu‖²_R + Σ_g λ_g‖L_g u_g‖_q^q` for complex data)
- `hyper` - `NamedTuple`: other estimated quantities noise precision `τn` and signal precisions `τs` (one per group) for every formulation, shape parameters `q` for the Bayesian formulation
- `iterations` - `Int`: number of iterations of the outer loop
- `converged` - `Bool`: whether the stopping criterion was met
- `history` - `Vector{Float64}`: stopping criterion (relative `ℓ1` variation of `u`) at each iteration
- `precision` - `Nothing`, `Hermitian`, `SparseMatrixCSC` or `Vector{<:Hermitian}`: posterior precision `Τ = τn (Hᴴ H + Lᴴ D L)` of `vec(u)` when `solve(...; precision = true)` — dense for a dense operator, sparse for an assembled space–frequency problem, one `nu × nu` block per sample for independent or block-diagonal samples, `nothing` otherwise
- `posterior` - `Nothing`, `Posterior` or `SamplewisePosterior`: posterior model (factorization of the precision) used by [`posterior_std`](@ref), [`posterior_covariance`](@ref) and [`posterior_samples`](@ref)
- `weights` - `Nothing`, `SolverWeights` or `Vector{<:SolverWeights}`: weights of the last iteration, one per sample for a frequency-by-frequency resolution, `nothing` for `Gibbs` (see [`SolverWeights`](@ref))
- `trace` - `Nothing`, `SolverTrace` or `Vector{<:SolverTrace}`: quantities recorded at each iteration (residual, penalties, parameters) when `solve(...; trace = true)`, one trace per sample for a frequency-by-frequency resolution (see [`SolverTrace`](@ref) and [`convergenceplot`](@ref))

**Example**
```julia
sol = solve(prob, Bayesian(Lq(1.0)); precision = true)
sol.u, sol.λ                  # reconstruction and regularization parameter
sol.hyper.τn, sol.hyper.q     # other estimated quantities
sol.converged, sol.iterations
posterior_std(sol)            # uses sol.posterior
```
"""
struct InverseSolution{U, L, H<:NamedTuple, Q, P, W, T}
    u::U
    λ::L
    hyper::H
    iterations::Int
    converged::Bool
    history::Vector{Float64}
    precision::Q
    posterior::P
    weights::W
    trace::T
end
InverseSolution(u, λ, hyper, iterations, converged, history, precision, posterior) =
    InverseSolution(u, λ, hyper, iterations, converged, history, precision, posterior, nothing, nothing)

function Base.show(io::IO, ::MIME"text/plain", sol::InverseSolution)
    println(io, "InverseSolution")
    println(io, "  unknown:    ", summary(sol.u))
    println(io, "  λ:          ", sol.λ)
    isempty(sol.hyper) || println(io, "  hyper:      ", sol.hyper)
    sol.precision === nothing || println(io, "  precision:  ", summary(sol.precision))
    print(io, "  iterations: ", sol.iterations, sol.converged ? " (converged)" : " (not converged)")
end
