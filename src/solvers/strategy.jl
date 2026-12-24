# Resolution strategy -------------------------------------------------------------------------
#
# A space–frequency problem regularized with Lq terms only is solved frequency by frequency (the papers treat each frequency independently); with at least one mixed norm Lpq, the frequencies are coupled through the weights and the problem is solved as a whole, block by block. With an operator on the columns (Lpq with Lc, Lf in MSSP 2018), the samples are coupled in the linear systems: the space–frequency or space–time problem is assembled (vectorized, sparse block-diagonal H for space–frequency problems) and solved as a whole.Single-frequency problems are always solved as a whole.

"""Do the regularization terms couple the samples (frequencies)?"""
abstract type SampleCoupling end

"""`Lq` terms only: the samples are independent."""
struct IndependentSamples <: SampleCoupling end

"""At least one mixed norm `Lpq`: the samples are coupled through the weights."""
struct CoupledSamples <: SampleCoupling end

"""At least one operator along the samples (`Lpq` with `Lc`): the samples are coupled in the
linear systems."""
struct SmoothedSamples <: SampleCoupling end

"""
    sample_coupling(prior)

Coupling of the samples induced by a regularization term (dispatch on its type).

**Inputs**
- `prior` - `RegularizationTerm`: `Lq`, `Lpq`, `ARD` or `Groups`

**Outputs**
- `c` - `IndependentSamples()` (`Lq` or `ARD` terms only), `CoupledSamples()` (at least one `Lpq`
  term) or `SmoothedSamples()` (at least one `Lpq` term with `Lc`)
"""
sample_coupling(::Union{Lq,ARD}) = IndependentSamples()
sample_coupling(::Lpq) = CoupledSamples()
sample_coupling(::SampleSmoothedLpq) = SmoothedSamples()
sample_coupling(G::Groups) = mapreduce(sample_coupling, strongest, G.terms)

# Strongest coupling of two terms: SmoothedSamples > CoupledSamples > IndependentSamples
strongest(::IndependentSamples, b::SampleCoupling) = b
strongest(a::SmoothedSamples, ::SampleCoupling) = a
strongest(a::CoupledSamples, ::IndependentSamples) = a
strongest(::CoupledSamples, b::Union{CoupledSamples,SmoothedSamples}) = b

"""How a problem is solved: as a whole, or sample by sample."""
abstract type Strategy end
struct Joint <: Strategy end
struct PerSample <: Strategy end
struct Assembled <: Strategy end

strategy(::InverseProblem, f::Formulation) = Joint()
strategy(::InverseProblem{<:BlockDiagonalOperator}, f::Formulation) = strategy(sample_coupling(f.prior))
strategy(::InverseProblem{<:Union{DenseOperator,SparseOperator}}, f::Formulation) = dense_strategy(sample_coupling(f.prior))
strategy(::IndependentSamples) = PerSample()
strategy(::CoupledSamples) = Joint()
strategy(::SmoothedSamples) = Assembled()
dense_strategy(::SampleCoupling) = Joint()
dense_strategy(::SmoothedSamples) = Assembled()

"""
    solve(prob, formulation[, algorithm]; R = nothing, precision = false, tol = 1e-8, maxiter, init, trace = false)

Solve the inverse problem `prob` with the given regularization `formulation`. When the algorithm is omitted, [`default_algorithm`](@ref) is used.

For a space–frequency problem (block-diagonal operator), the resolution strategy depends on the regularization terms (dispatch on [`sample_coupling`](@ref)):

* `Lq` or `ARD` terms only: frequency-by-frequency resolution — each frequency is an independent problem with its own regularization parameter(s), hyperparameters and stopping criterion, solved in parallel;
* at least one `Lpq` term: the mixed norm couples the frequencies, the space–frequency problem is solved as a whole.

Single-frequency and space–time problems are always solved as a whole.

**Inputs**
- `prob` - `InverseProblem`: inverse problem
- `formulation` - `Formulation`: `Additive`, `Multiplicative` or `Bayesian`
- `algorithm` - `Algorithm`: resolution algorithm (`IR()` for `Additive` and
  `Multiplicative`, `MAP()` for `Bayesian`); optional, see [`default_algorithm`](@ref) (`Bayesian(ARD())` uses the element-wise algorithm)
- `R` - `Nothing`, `UniformScaling`, `Diagonal`, `AbstractVector` or `AbstractMatrix`: known noise covariance — not provided (default, equivalent to `I`), `σ²I`, the noise variances (vector, or matrix with the layout of `y`), or a full covariance (real symmetric or complex Hermitian, positive definite) for correlated measurement channels: `ny × ny` matrix of the measurement points (common to all the samples of matrix data), vector of `ns` such matrices (one per frequency), or `length(y) × length(y)` matrix of all the data in the order of `vec(y)` (not for space–frequency problems, whose frequencies would be coupled). A full matrix of the size of `y` is read as variances unless wrapped in `Symmetric` or `Hermitian`. The data fidelity is `‖y - Hu‖²_{R⁻¹}`, handled by whitening with the Cholesky factor `R = C Cᴴ`
- `precision` - `Bool`: also return the posterior precision `Τ = τn (Hᴴ H + Lᴴ D L)` of the Gaussian approximation at the solution (`sol.precision`: dense, sparse for an assembled space–frequency problem, or one `nu × nu` block per frequency for independent or block-diagonal frequencies) and the posterior model (`sol.posterior`) used by [`posterior_std`](@ref), [`posterior_covariance`](@ref), [`posterior_samples`](@ref) and [`credible_interval`](@ref). For the additive and multiplicative formulations, `τn = 1` when `R` is given (`R` is then taken as the exact noise covariance); otherwise `τn` is the most probable noise precision given `λ` at the fixed point, `τn = N / yᴴ(y - Hu)` (`sol.hyper.τn`); the signal precisions `sol.hyper.τs` follow from `λ_g = 2τs_g / (q_g τn)` (real data) or `λ_g = τs_g / τn` (complex data)
- `tol` - `Real`: tolerance on the relative `ℓ1` variation of `u`
- `maxiter` - `Integer`: maximum number of iterations (100 by default, 200 for the element-wise algorithm of an `ARD` prior); a warning is displayed when the algorithm stops before convergence
- `init` - `Real`, `ParameterChoice`, `Formulation`, `InverseSolution` or `AbstractVector`: starting point of the algorithm, whose accepted values depend on the algorithm. `IR`, `MAP` and the element-wise algorithm start from a Tikhonov solution or from a solution already computed: `init` is the regularization parameter of the former, or the rule selecting it (`Heuristic()`, `LambdaMax()`, `LCurve()`, or any other [`ParameterChoice`](@ref) except `SCurve`; `Discrepancy()` and `UPRE()` require `R`); by default, the parameter choice of the formulation for `Additive` (`LCurve()` if several values of `λ` are given, `Heuristic()` for `SCurve`), `Heuristic()` for `Multiplicative`, `LCurve()` for `Bayesian` (`Heuristic()` for a sparse operator) and `LambdaMax()` for `Bayesian(ARD())`; or an `InverseSolution`, of which only `u` is used (not used by `Additive` with quadratic terms only, solved directly). [`Gibbs`](@ref) starts from a solution: `init` is an `InverseSolution`, of which `u` and `hyper.τn` are used (frequency-by-frequency solution if the sampler runs frequency by frequency), a `Formulation` solved first on `prob`, or a vector of them (one per chain); by default, the MAP of the formulation with the shapes fixed at the values of the prior. An `InverseSolution` may come from another formulation, or from another problem with the same unknowns (same size and unit of `u`). The starting point influences the result of the non-convex problems (`q < 1`, multiplicative and Bayesian formulations): compare several ones in case of doubt; the components close to zero in a sparse starting point tend to remain so
- `trace` - `Bool`: record the residual, the penalties and the parameters at each iteration (`sol.trace`, see [`SolverTrace`](@ref) and [`convergenceplot`](@ref)); not used by `Gibbs`, whose chains are in `sol.posterior`

**Outputs**
- `sol` - `InverseSolution`: solution, regularization parameter(s), hyperparameters, convergence information and, if requested, posterior precision. For a frequency-by-frequency resolution, the quantities of each frequency are stacked as columns (`λ`: vector of length `nf`, or `G × nf` / `nu × nf` matrix; `hyper.τn`, `hyper.τs`, `hyper.q` likewise), `hyper` also contains the `iterations`, `converged` and `history` of each frequency, `iterations`/`converged`/`history` refer to the slowest frequency / all frequencies, and `precision` is a vector of `nu × nu` matrices

**Example**
```julia
prob = InverseProblem(H, y)
sol = solve(prob, Multiplicative(Lq(1.0)))                         # default algorithm (IR)
sol = solve(prob, Additive(Lq(2.0); λ = GCV()); R = σ² * I)        # known noise variance
sol = solve(prob, Bayesian(Lq(1.0)); R = σ² * I, precision = true) # with posterior precision
sol = solve(prob, Multiplicative(Lq(1.0)); R = Rc)                 # full covariance of correlated channels
sol = solve(prob, Multiplicative(Lq(2.0)); init = sol)             # started from a solution already computed
sol = solve(prob, Bayesian(Lq(1.0)), Gibbs(); init = sol)          # full Bayesian inference, started from a solution
```
"""
solve(prob::InverseProblem, f::Formulation; kwargs...) =
    solve(prob, f, default_algorithm(f); kwargs...)

function solve(prob::InverseProblem, f::Formulation, alg::Algorithm; kwargs...)
    supports(f, alg) || throw(ArgumentError(unsupported_message(f, alg)))
    s = strategy(prob, f)
    check_data(s, f, prob.y)
    check_request(alg, get(kwargs, :precision, false))
    R = get(kwargs, :R, nothing)
    check_rule(f, R)
    check_init_rule(get(kwargs, :init, nothing), R)
    sol = solve_strategy(s, prob, f, alg; check_trace(alg, resolve_init(alg, s, prob, values(kwargs)))...)
    return warn_convergence(warn_rule(sol, f), f, alg)
end

# Checks of the arguments, once per call (before the threaded loop over the samples) -------------------

# Algorithms able to solve each formulation (a new algorithm adds its method)
supports(::Formulation, ::Algorithm) = false
supports(::Union{Additive,Multiplicative}, ::IR) = true
supports(::Bayesian, ::MAP) = true
supports(::Bayesian, ::Gibbs) = true
supports(::Bayesian{<:ARDPrior}, ::MAP) = false
supports(::Bayesian{<:ARDPrior}, ::ElementWise) = true

compatible_algorithms(::Union{Additive,Multiplicative}) = "`IR()` (default)"
compatible_algorithms(::Bayesian) = "`MAP()` (default) or `Gibbs()`"
compatible_algorithms(::Bayesian{<:ARDPrior}) = "the element-wise algorithm (Relevance Vector Regression, default: omit the algorithm) or `Gibbs()`"

unsupported_message(f, alg) =
    "the algorithm `$(nameof(typeof(alg)))` does not solve a $(nameof(typeof(f))) formulation with a prior `$(nameof(typeof(f.prior)))`: use $(compatible_algorithms(f))"

# Zero data: the solution is u = 0, but the parameters estimated from the data are undefined (0/0 for the multiplicative formulations, infinite precisions for the Bayesian ones). An additive formulation returns u = 0.
check_data(::Strategy, ::Additive, y) = nothing
check_data(::PerSample, ::Additive, y) = nothing
check_data(::Strategy, f, y) = all(iszero, y) &&
    throw(ArgumentError("the data are all zero: the parameters of a $(nameof(typeof(f))) formulation cannot be estimated (the solution is u = 0)"))
function check_data(::PerSample, f, y)
    zero_samples = findall(col -> all(iszero, col), collect(eachcol(y)))
    isempty(zero_samples) || throw(ArgumentError("the data of the samples (columns of `y`) $(join(zero_samples, ", ", " and ")) are all zero: the parameters of a $(nameof(typeof(f))) formulation cannot be estimated (the solution is u = 0 for these samples, remove them from the problem)"))
    return nothing
end

# Rules using the noise level: it is given by R (checked here, `R = I` being then equivalent to `nothing`)
check_rule(x, R) = nothing
check_rule(f::Additive, R) = check_rule(f.λ, R)
check_rule(rule::Union{Discrepancy,UPRE}, ::Nothing) =
    throw(ArgumentError("the rule `$(nameof(typeof(rule)))` needs the noise level: give the noise covariance `R` (e.g. `R = σ² * I`, see `noise_variance`)"))

# `init`: a rule, or a formulation solved first (or several ones, one per chain of the Gibbs sampler)
check_init_rule(init, R) = check_rule(init, R)
check_init_rule(::SCurve, R) =
    throw(ArgumentError("`SCurve` cannot be used as `init`: its level is that of the regularization term of the formulation, not of the initial Tikhonov solution"))
check_init_rule(inits::AbstractVector, R) = foreach(init -> check_init_rule(init, R), inits)

check_request(::Algorithm, precision) = nothing
check_request(::Gibbs, precision) =
    precision === true && @warn "`precision = true` is not used by the Gibbs sampler (`sol.precision` is `nothing`): the posterior is given by the chains (`sol.posterior`, `posterior_covariance`, `posterior_std`, `credible_interval`)."

# Keyword `trace`: not used by the Gibbs sampler
check_trace(::Algorithm, kw::NamedTuple) = kw
function check_trace(::Gibbs, kw::NamedTuple)
    get(kw, :trace, false) === true && @warn "`trace = true` is not used by the Gibbs sampler (`sol.trace` is `nothing`): the draws of the chains are in `sol.posterior` (see `chainplot`)."
    return Base.structdiff(kw, NamedTuple{(:trace,)})
end

# Keyword `init`: a solution given to the IR, MAP and element-wise algorithms is checked and replaced by its field `u` (`nu × ns` matrix), the only quantity they use. The Gibbs sampler also uses its noise precision (`gibbs_start`, solvers/gibbs.jl).
resolve_init(alg, s, prob, kw::NamedTuple) =
    haskey(kw, :init) ? merge(kw, (init = initial_field(alg, s, prob, kw.init),)) : kw

initial_field(alg, s, prob, init) = init
initial_field(alg::Union{IR,MAP,ElementWise}, s, prob, init) =
    throw(ArgumentError("`init` of the algorithm `$(nameof(typeof(alg)))` must be a regularization parameter, a parameter choice rule or an InverseSolution, got $(typeof(init))"))
initial_field(::Union{IR,MAP,ElementWise}, s, prob, init::Union{Nothing,Real,ParameterChoice}) = init
function initial_field(::Union{IR,MAP,ElementWise}, s, prob, sol::InverseSolution)
    nu, ns = unknown_size(prob)
    length(sol.u) == nu * ns ||
        throw(DimensionMismatch("initial solution of size $(size(sol.u)), expected $nu × $ns unknowns"))
    eltype(sol.u) <: Real || eltype(prob.y) <: Complex || operator_eltype(prob.H) <: Complex ||
        throw(ArgumentError("complex initial solution for a problem with real data"))
    U = reshape(sol.u, nu, ns)
    has_zero_start(s, U) &&
        throw(ArgumentError("the initial solution is zero (or zero for some frequencies solved independently): the iterations cannot leave this point, give another starting point (`init`)"))
    return U
end

operator_eltype(op::Union{DenseOperator,SparseOperator}) = eltype(op.H)
operator_eltype(op::BlockDiagonalOperator) = eltype(first(op.blocks))

has_zero_start(::Strategy, U) = all(iszero, U)
has_zero_start(::PerSample, U) = any(u -> all(iszero, u), eachcol(U))

# Convergence warning, once per call: iterative algorithms, and chains of the Gibbs sampler (`warn_chains`, solvers/gibbs.jl)
function warn_convergence(sol, f, alg)
    sol.converged && return sol
    samples = haskey(sol.hyper, :converged) ? " for $(count(!, sol.hyper.converged)) of $(length(sol.hyper.converged)) samples (`sol.hyper.converged`)" : ""
    @warn "$(nameof(typeof(alg))): no convergence after $(sol.iterations) iterations$samples. Check the stopping criterion (`sol.history`), increase `maxiter` or change the starting point (`init`)."
    return sol
end
warn_convergence(sol, f, alg::Gibbs) = warn_chains(sol, f, alg.nchains)

# Parameter choice rule without solution, once per call
function warn_rule(sol, f)
    status = get(sol.hyper, :rule_satisfied, true)
    all(status) && return sol
    samples = status isa AbstractVector ? " for $(count(!, status)) of $(length(status)) samples (`sol.hyper.rule_satisfied`)" : ""
    @warn "the parameter choice rule `$(nameof(typeof(f.λ)))` has no solution$samples: $(rule_failure(f.λ))"
    return sol
end
rule_failure(::InteriorRule) = "its criterion has no interior minimum, the parameter of the L-curve is used instead."
rule_failure(::Discrepancy) = "the residual cannot be equal to the noise level (noise covariance `R` too small, or data below the noise level), a bound of the search interval is used instead."
rule_failure(::SCurve) = "the level cannot be reached, a bound of the search interval is used instead."

solve_strategy(::Joint, prob, f, alg; kwargs...) = solve_joint(prob, f, alg; kwargs...)

# Frequency-by-frequency resolution ---------------------------------------------------------

# Per-sample quantities stacked as columns
stack_samples(x::AbstractVector{<:Real}) = x
stack_samples(x::AbstractVector{<:AbstractVecOrMat}) = reduce(hcat, x)
stack_samples(x) = x

# Precisions and posterior models of the samples (nothing if not requested)
gather_weights(::Nothing, sols) = nothing
gather_weights(::SolverWeights, sols) = [s.weights for s in sols]
gather_traces(::Nothing, sols) = nothing
gather_traces(::SolverTrace, sols) = [s.trace for s in sols]
gather_posteriors(::Nothing, sols) = (nothing, nothing)
gather_posteriors(::Posterior, sols) =
    ([s.precision for s in sols], SamplewisePosterior([s.posterior for s in sols]))
gather_posteriors(::MCMCPosterior, sols) = (nothing, SamplewisePosterior([s.posterior for s in sols]))

# Initialization of sample j: unchanged, except a solution of the whole problem, whose column j is taken
# (field: `resolve_init`; Gibbs sampler: `sample_init(::InverseSolution, j)`, solvers/gibbs.jl)
sample_init(init, j) = init
sample_init(U::AbstractMatrix, j) = U[:, j:j]
sample_keywords(kw::NamedTuple, j) = haskey(kw, :init) ? merge(kw, (init = sample_init(kw.init, j),)) : kw

# Algorithm of each sample: the same, except the random number generator of the Gibbs sampler —
# one independent generator per sample, seeded from the one of the algorithm (reproducible, and
# safe for the threaded loop)
sample_algorithms(alg::Algorithm, n) = fill(alg, n)
sample_algorithms(alg::Gibbs, n) = [with_rng(alg, Random.Xoshiro(rand(alg.rng, UInt64))) for _ in 1:n]

function solve_strategy(::PerSample, prob, f, alg; R = nothing, kwargs...)
    noise = noise_model(R, prob.y)
    noises = [sample_noise(noise, j, size(prob.y, 1)) for j in axes(prob.y, 2)]   # checked before the threaded loop
    blocks = prob.H.blocks
    sols = Vector{InverseSolution}(undef, length(blocks))
    algs = sample_algorithms(alg, length(blocks))
    kw = values(kwargs)
    Threads.@threads for j in eachindex(blocks)
        sols[j] = solve_joint(InverseProblem(blocks[j], prob.y[:, j]), f, algs[j];
                              R = noises[j], sample_keywords(kw, j)...)
    end
    u = reduce(hcat, [s.u for s in sols])
    λ = stack_samples([s.λ for s in sols])
    hyper = (; (k => stack_samples([s.hyper[k] for s in sols]) for k in keys(sols[1].hyper))...,
             iterations = [s.iterations for s in sols],
             converged = [s.converged for s in sols],
             history = [s.history for s in sols])
    slowest = argmax([s.iterations for s in sols])
    Q, post = gather_posteriors(sols[1].posterior, sols)
    return InverseSolution(u, λ, hyper, sols[slowest].iterations, all(s.converged for s in sols),
                           sols[slowest].history, Q, post, gather_weights(sols[1].weights, sols), gather_traces(sols[1].trace, sols))
end

# Assembled resolution (operator along the samples) -------------------------------------------
#
# The problem is vectorized: u = vec(U), y = vec(Y), H block-diagonal (sparse) for a space–frequency problem or the space–time convolution matrix; each group g of rows r_g becomes the group sample_rows(r_g, nu, ns) with the operator kron(Lc_g, L_g) and a mixed norm on the (size(L_g, 1) × size(Lc_g, 1)) matrix L_g U_g Lc_gᵀ.

assembled_operator(op::BlockDiagonalOperator) = blockdiag(sparse.(op.blocks)...)
assembled_operator(op::Union{DenseOperator,SparseOperator}) = op.H

# kron(samples, space), kept as I when both are the identity
vectorized_operator(L::UniformScaling, ::Nothing, n, ns) =
    is_identity(L) ? I : space_sample_operator(n, ns; L)
vectorized_operator(L, ::Nothing, n, ns) = space_sample_operator(n, ns; L)
vectorized_operator(L, Lc::AbstractMatrix, n, ns) = space_sample_operator(n, ns; L, Lc)

sample_count(::Nothing, ns) = ns
sample_count(Lc::AbstractMatrix, ns) = size(Lc, 1)

vectorized(t::Lq, n, ns) = Lq(t.q; L = vectorized_operator(t.L, nothing, n, ns))
vectorized(t::Lpq, n, ns) =
    Lpq(t.p, t.q; L = vectorized_operator(t.L, t.Lc, n, ns), samples = sample_count(t.Lc, ns))

function vectorized(prior::RegularizationTerm, nu, ns)
    G = groups(prior, nu)
    return Groups([sample_rows(rows, nu, ns) for rows in G.rows],
                  Tuple(vectorized(t, length(rows), ns) for (rows, t) in zip(G.rows, G.terms)))
end

with_prior(f::Additive, prior) = Additive(prior, f.λ)
with_prior(::Multiplicative{<:Any,C}, prior) where {C} = Multiplicative{typeof(prior),C}(prior)
with_prior(f::Bayesian, prior) = Bayesian(prior, f.τn, f.τs, f.q, f.shape_bounds)

# Noise model of the vectorized data vec(y): variances flattened, Cholesky factors unchanged (their blocks follow vec(y))
vectorized_noise(::Nothing) = nothing
vectorized_noise(σ2::AbstractArray) = vec(σ2)
vectorized_noise(R::NoiseCovariance) = R

function solve_strategy(::Assembled, prob, f, alg; R = nothing, precision = false, kwargs...)
    nu, ns = unknown_size(prob)
    ns > 1 || throw(ArgumentError("an operator along the samples (Lc) requires several frequencies or time samples"))
    noise = noise_model(R, prob.y)
    pv = InverseProblem(assembled_operator(prob.H), vec(prob.y))
    sol = solve_joint(pv, with_prior(f, vectorized(f.prior, nu, ns)), alg;
                      R = vectorized_noise(noise),
                      precision = posterior_request(precision, nu), kwargs...)
    return InverseSolution(reshape(sol.u, nu, ns), sol.λ, sol.hyper, sol.iterations,
                           sol.converged, sol.history, sol.precision, sol.posterior, sol.weights, sol.trace)
end
