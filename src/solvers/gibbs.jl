# Full Bayesian inference — hybrid Gibbs sampler (Aucejo & De Smet, MSSP 2018) ------------------
#
# Complete Bayesian formulation (Eq. (18)): generalized Gaussian priors of shape q_g and precision τs_g on the groups, normal likelihood of precision τn, Gamma hyperpriors on τs_g and τn, truncated Gamma hyperpriors on q_g (`shape_bounds`). At each iteration (Section 3):
#   a. q_g  ~ p(q_g | u, τs_g) constrained HMC (non-standard full conditional, Eq. (19))
#   b. τs_g ~ Gamma(a + kM_g/q_g, b + φ_g ‖L_g u_g‖_q^q) (Eq. (20), with a → 0 instead of a = 1, see `HYPER_A`)
#   c. τn   ~ Gamma(a + ν, b + c ‖y - Hu‖²) (Eq. (21), with a → 0)
#   d. u    ~ N(μ, (τn (Hᴴ H + Lᴴ D L))⁻¹) Gaussian approximation of the full conditional at its mode μ, computed by the IR algorithm (Eqs. (34)–(36)); D = λu W are the weights of its last linear solve, λu_g = τs_g / τn (the scale φ_g / c is included in W, see `penalty_scale`)
#      (`ModeApproximation()`, default). With `ScaleMixture()` (not in the paper, 0 < q ≤ 2), step d is exact: latent precisions σᵢ of the Gaussian scale mixture representation of the generalized Gaussian prior (exponentially tilted stable; inverse Gaussian for q = 1), then u ~ N(μ_σ, (τn (Hᴴ H + Lᴴ D_σ L))⁻¹), c τn D_σ = σ.
# Several chains (`Gibbs(; nchains)`, 4 by default) run in parallel from dispersed starting points; their draws are pooled, and their agreement is checked by the rank-normalized split R̂ (Vehtari et al. 2021).
# Hyperparameters fixed in `Bayesian` are not sampled (extended and standard formulations, Section 3.5). The sampler starts from a solution of any formulation (u0, τn0) — by default the MAP of the formulation with the shapes fixed at the values of the prior (`default_start`), as in the paper; τs0 is the mode of its full conditional given u0 and the initial shapes q0 of the prior.

"""Starting point of the sampler: unknown `u` (`nu × ns`) and noise precision `τn`."""
struct GibbsStart{U<:AbstractMatrix}
    u::U
    τn::Float64
end

# Starting point from an initialization: a solution, a formulation solved first, or (default) the MAP with fixed shapes
function gibbs_start(sol::InverseSolution, prob, f, R, tol, maxiter, inner_tol, inner_maxiter)
    nu, ns = unknown_size(prob)
    length(sol.u) == nu * ns ||
        throw(DimensionMismatch("initial solution of size $(size(sol.u)), expected $nu × $ns unknowns"))
    haskey(sol.hyper, :τn) && sol.hyper.τn isa Real ||
        throw(ArgumentError("the initial solution must carry a scalar noise precision `hyper.τn`"))
    return GibbsStart(reshape(sol.u, nu, ns), Float64(sol.hyper.τn))
end
gibbs_start(s::GibbsStart, prob, f, R, tol, maxiter, inner_tol, inner_maxiter) = s
gibbs_start(::Nothing, prob, f, R, tol, maxiter, inner_tol, inner_maxiter) =
    gibbs_start(default_start(prob, f, R, tol, maxiter, inner_tol, inner_maxiter),
                prob, f, R, tol, maxiter, inner_tol, inner_maxiter)
gibbs_start(init::Formulation, prob, f, R, tol, maxiter, inner_tol, inner_maxiter) =
    gibbs_start(solve_strategy(strategy(prob, init), prob, init, default_algorithm(init); R, tol, maxiter), prob, f, R, tol, maxiter, inner_tol, inner_maxiter)
gibbs_start(init, prob, f, R, tol, maxiter, inner_tol, inner_maxiter) =
    throw(ArgumentError("`init` of the Gibbs sampler must be a formulation, an InverseSolution or `nothing`, got $(typeof(init))"))

# Default starting point (Section 3.1 of MSSP 2018, Eq. (24)): MAP of the formulation with the shapes fixed at the values q0 of the prior (`q = Fixed()`), or the MAP of the element-wise model for an ARD prior. The shapes are not estimated: with estimated shapes, the MAP can be a degenerate mode (u ≈ 0, q → lb).
default_start(prob, f::Bayesian, R, tol, maxiter, inner_tol, inner_maxiter) =
    solve_joint(prob, Bayesian(f.prior, f.τn, f.τs, Fixed(), f.shape_bounds), MAP(); R, tol, maxiter)
default_start(prob, f::Bayesian{<:ARDPrior}, R, tol, maxiter, inner_tol, inner_maxiter) =
    solve_joint(prob, f, ElementWise(); R, tol, maxiter)

# Starting point of sample j of a frequency-by-frequency resolution (see `solve_strategy(::PerSample, …)`)
function sample_init(sol::InverseSolution, j)
    τn = sol.hyper.τn
    τn isa AbstractVector ||
        throw(ArgumentError("the initial solution must have been solved frequency by frequency (one noise precision per frequency)"))
    return GibbsStart(sol.u[:, j:j], Float64(τn[j]))
end
sample_init(init::AbstractVector, j) = [sample_init(x, j) for x in init]   # one start per chain

# Several chains ------------------------------------------------------------------------------------
#
# Starting points: one per chain (vector `init`), or the start of the first chain and over-dispersed
# perturbations of it for the others (Gelman & Rubin 1992): u0 + δ, δ = s z, z ~ N(0, I) (circular
# complex for complex unknowns), with s such that ‖H δ‖² = N / τn0 — one noise level of extra misfit,
# whatever the sparsity of u0 —, and τn0 e^ζ, ζ ~ N(0, 1). Chains that keep their starting point then
# disagree and are detected by R̂. A larger perturbation (e.g. of the size of u0) fits the data so
# poorly that a chain can fall into the degenerate state u ≈ 0, τs → ∞, τn ≈ N / ‖y‖², and stay there.

function gibbs_starts(init::AbstractVector, m, rng, c, args...)
    length(init) == m ||
        throw(ArgumentError("`init` gives $(length(init)) starting points for $m chains (`Gibbs(; nchains)`)"))
    return [gibbs_start(x, args...) for x in init]
end
function gibbs_starts(init, m, rng, c, args...)
    s = gibbs_start(init, args...)
    return [s; [disperse(rng, s, c) for _ in 2:m]]
end

# ‖H Z‖ (whitened operator; Z: nu × ns)
operator_norm2(c::Union{DenseCache,SparseCache}, Z) = sum(abs2, c.H * vec(Z))
operator_norm2(c::BlockCache, Z) = sum(j -> sum(abs2, c.blocks[j].H * view(Z, :, j)), eachindex(c.blocks))

# Starting point in normalized units
normalized_start(x::GibbsStart, s::Normalization) = GibbsStart(x.u ./ s.u, x.τn * s.y^2)

function disperse(rng, s::GibbsStart, c)
    Z = randn(rng, eltype(c), size(s.u))
    h2 = operator_norm2(c, Z)
    scale = h2 > 0 ? sqrt(ndata(c) / (s.τn * h2)) : 0.0
    return GibbsStart(s.u .+ scale .* Z, s.τn * exp(randn(rng)))
end

# One independent generator per chain, seeded from the one of the algorithm (reproducible whatever
# the number of threads)
chain_generators(alg::Gibbs) = [Random.Xoshiro(rand(alg.rng, UInt64)) for _ in 1:alg.nchains]

"""Draws of one chain after burn-in and thinning, and the HMC samplers of its shapes."""
struct ChainDraws{A<:AbstractArray{<:Any,3}}
    u::A
    τn::Vector{Float64}
    τs::Matrix{Float64}
    q::Matrix{Float64}
    samplers::Vector{ShapeSampler}
end

# Runs `chain(rng, start)` for each chain, in parallel (tasks; nested in the threaded loop over the
# frequencies of a frequency-by-frequency resolution)
function run_chains(chain, rngs, starts)
    length(starts) == 1 && return [chain(rngs[1], starts[1])]
    tasks = [Threads.@spawn chain(rngs[i], starts[i]) for i in eachindex(starts, rngs)]
    return map(tasks) do t
        try
            fetch(t)
        catch e
            e isa TaskFailedException ? throw(e.task.exception) : rethrow()
        end
    end
end

# Convergence thresholds: R̂ (several chains), Geweke z-score (single chain), ESS (warning only)
const RHAT_MAX = 1.01
const GEWEKE_MAX = 2.0
const ESS_MIN = 100

# Diagnostics of a hyperparameter from its chains (columns of X): R̂, bulk ESS, Geweke z-score of the
# worst chain (NaN for a fixed hyperparameter)
function chain_diagnostics(X::AbstractMatrix{<:Real})
    all(==(first(X)), X) && return (rhat = NaN, ess = NaN, z = NaN)      # fixed hyperparameter
    zs = [geweke(view(X, :, j)) for j in axes(X, 2)]
    z = any(isnan, zs) ? NaN : zs[argmax(abs.(zs))]
    return (rhat = rhat(X), ess = ess_bulk(X), z = z)
end

chain_converged(m, d) = m > 1 ? (isfinite(d.rhat) && d.rhat < RHAT_MAX) : (isfinite(d.z) && abs(d.z) < GEWEKE_MAX)

# Chains of a scalar quantity as a matrix, one chain per column
chain_columns(draws, get) = reduce(hcat, [get(d) for d in draws])

pooled_draws(draws) = (cat((d.u for d in draws)...; dims = 3), reduce(vcat, [d.τn for d in draws]),
                       reduce(hcat, [d.τs for d in draws]), reduce(hcat, [d.q for d in draws]))

# Pooled draws in the units of the problem (`utils/scaling.jl`): each draw of τs with its own shapes q, or a common exponent (2, `ARD` prior)
physical_draws(τnspec, u, τn, τs, q, s::Normalization) = physical_draws(τnspec, u, τn, τs, q, q, s)
physical_draws(τnspec, u, τn, τs, q, exponent, s::Normalization) =
    (physical_unknown(u, s), physical_noise(τnspec, τn, s), physical_signal(τs, exponent, s), q)

# Draws of the hyperparameters, or fixed values (dispatch on the specification of `Bayesian`)
draw_shape(::Estimated, rng, s, F, q, v, τ, bounds, adapt, it) =
    hmc_shape!(rng, s, F, q, v, τ, bounds; adapt, iteration = it)
draw_shape(::Fixed, rng, s, F, q, v, τ, bounds, adapt, it) = q

draw_signal(::Estimated, rng, F, v, q, τ) = draw_signal_precision(rng, F, v, q)
draw_signal(::Union{Real,AbstractVector{<:Real}}, rng, F, v, q, τ) = τ

draw_noise(::Estimated, rng, F, N, r2, τ) = draw_noise_precision(rng, F, N, r2)
draw_noise(τspec::Real, rng, F, N, r2, τ) = float(τspec)

initial_gibbs_noise(::Estimated, start) = start.τn
initial_gibbs_noise(τ::Real, start) = float(τ)

# u ~ N(μ, (τn A)⁻¹), A = Hᴴ H + Lᴴ D L (samplers of `posterior.jl`), with the factorization of A computed by the last solve of `sys`, of weights D
function draw_conditional(rng, sys, D, τn, μ)
    δ = centered_samples(rng, sys.c, sys.S, D, last_factor(sys, D), τn, 1)
    return μ .+ reshape(δ, size(μ))
end

"""
    solve_joint(prob, f::Bayesian, alg::Gibbs; R = nothing, tol = 1e-8, maxiter = 100, inner_tol = 1e-6, inner_maxiter = 100, init = nothing)

Full Bayesian inference (MSSP 2018): hybrid Gibbs sampler of the hierarchical model of `f` (see [`Gibbs`](@ref)).

**Inputs**
- `prob` - `InverseProblem`: inverse problem
- `f` - `Bayesian`: Bayesian formulation (`Lq` priors); hyperparameters marked `Estimated()` are sampled, the others are kept at their values
- `alg` - `Gibbs`: settings of the sampler; `alg.u_step` selects the draw of `u`, Gaussian approximation at the conditional mode (`ModeApproximation()`, as in the paper) or exact scale-mixture sampler (`ScaleMixture()`, 0 < q ≤ 2, fixed or estimated)
- `R` - noise covariance (see [`solve`](@ref)), `nothing` if not provided
- `tol`, `maxiter` - tolerance and maximum number of iterations of the initialization solve
- `inner_tol` - `Real`: tolerance of the IR algorithm computing the conditional mode of `u` at each iteration (warm-started from the previous mode; `ModeApproximation()` only)
- `inner_maxiter` - `Integer`: maximum number of IR iterations
- `init` - `Nothing`, `Formulation`, `InverseSolution` or a vector of them (one per chain): starting point — solution of a formulation solved first (`Additive`, `Multiplicative`, `Bayesian`…), a solution already computed, or by default the MAP of `f` with the shapes fixed at the values `q0` of the prior (`MAP()`, `q = Fixed()`, Eq. (24) of MSSP 2018). Its `u` and noise precision `hyper.τn` start the first chain, the other chains starting from over-dispersed perturbations of it; the signal precisions start at the mode of their full conditional given `u` and the shapes of the prior
- `precision` - not used (`solve` warns when it is `true`): the posterior is given by the chains, always returned in `sol.posterior`

**Outputs**
- `sol` - `InverseSolution`: posterior median of `u` (draws of all the chains), median of `λ_g = τs_g / τn`, `hyper` (medians of `τn`, `τs`, `q`; rank-normalized split R̂ `rhat_τn`, `rhat_τs`, `rhat_q`; bulk effective sample sizes `ess_τn`, `ess_τs`, `ess_q`; Geweke z-scores of the worst chain `geweke_τn`, `geweke_τs`, `geweke_q`; acceptance rates `acceptance_q` of the HMC updates, averaged over the chains — `NaN` for fixed hyperparameters), `iterations` (number of iterations of each chain), `converged` (several chains: `R̂ < 1.01` for every sampled hyperparameter; a single chain: `|z| < 2`), empty `history`, and the pooled chains in `sol.posterior`

**References**
- M. Aucejo, O. De Smet. On a full Bayesian inference for force reconstruction problems. *Mechanical Systems and Signal Processing*, 104:36–59, 2018. [doi:10.1016/j.ymssp.2017.10.023](https://doi.org/10.1016/j.ymssp.2017.10.023)
"""
function solve_joint(prob::InverseProblem, f::Bayesian, alg::Gibbs; R = nothing, precision = false,
                     tol = 1e-8, maxiter = 100, inner_tol = 1e-6, inner_maxiter = 100, init = nothing)
    c, reg = setup(prob, f.prior, R)
    check_u_step(alg.u_step, f, reg)                    # before the (costly) initialization
    rngs = chain_generators(alg)
    s = normalization(c, f.τs)                          # chains in normalized units (`utils/scaling.jl`)
    cn = normalize_cache(c, s)
    starts = [normalized_start(x, s) for x in
              gibbs_starts(init, alg.nchains, alg.rng, c, prob, f, R, tol, maxiter, inner_tol, inner_maxiter)]
    τnspec0 = noise_spec(f.τn, R)
    τnspec = normalized_noise(τnspec0, s)
    draws = run_chains(rngs, starts) do rng, start
        gibbs_solve(alg.u_step, f, alg, cn, reg, τnspec, start, rng, inner_tol, inner_maxiter)
    end
    return gibbs_solution(prob, f, τnspec0, draws, s, alg.burnin + alg.nsamples * alg.thin)
end

"""
    solve_joint(prob, f::Bayesian{<:ARDPrior}, alg::Gibbs; R = nothing, tol = 1e-8, maxiter = 200, init = nothing)

Full Bayesian inference of the element-wise model of an [`ARD`](@ref) prior (Relevance Vector Regression, Tipping, JMLR 2001): Gibbs sampler drawing, at each iteration, the element-wise precisions `τᵢ ~ Gamma(aᵢ + k/2, b + φ |vᵢ|²)` (flat hyperprior, `aᵢ = 1`; `v = L u`; `k = 1, φ = 1/2` real, `k = 2, φ = 1` complex), the noise precision `τn` (if `Estimated()`) and `u` from its full conditional, which is exactly Gaussian, `N(μ, (τn (Hᴴ H + Lᴴ Λ L))⁻¹)` with `Λ = φ τ / (c τn)` and `μ` the corresponding weighted Tikhonov solution. All the conditionals are standard: the sampler is exact (no HMC, no Gaussian approximation).

**Inputs**
- `prob` - `InverseProblem`: inverse problem
- `f` - `Bayesian`: Bayesian formulation with an `ARD` prior
- `alg` - `Gibbs`: settings of the sampler (`leapfrog` is not used)
- `R` - noise covariance (see [`solve`](@ref)), `nothing` if not provided
- `tol`, `maxiter` - tolerance and maximum number of iterations of the initialization solve
- `init` - `Nothing`, `Formulation`, `InverseSolution` or a vector of them (one per chain): starting point (see the method for `Lq` priors) — by default the MAP of `f` (element-wise algorithm, Relevance Vector Regression). The element-wise precisions start at the mode of their full conditional given its `u`
- `precision` - not used (`solve` warns when it is `true`): the posterior is given by the chains, always returned in `sol.posterior`

**Outputs**
- `sol` - `InverseSolution`: posterior median of `u`, median of the element-wise parameters `Λ = φτ / (cτn)` (layout of `L u`) in `sol.λ`, `hyper` (medians of `τn` and of the element-wise precisions `τs`, layout of `L u`; R̂ `rhat_τn`, `rhat_τs`; bulk effective sample sizes `ess_τn`, `ess_τs`; Geweke z-scores of the worst chain `geweke_τn`, `geweke_τs` — `NaN` for a fixed `τn`), `iterations` (of each chain), `converged` (`R̂ < 1.01` for `τn` with several chains, `|z| < 2` with a single chain: the heavy-tailed chains of the precisions of irrelevant components are not tested), empty `history`, and the pooled chains in `sol.posterior` (`τs`: one row per component of `L u`, `q`: empty)

**References**
- M. E. Tipping. Sparse Bayesian learning and the relevance vector machine. *Journal of Machine Learning Research*, 1:211–244, 2001.
"""
function solve_joint(prob::InverseProblem, f::Bayesian{<:ARDPrior}, alg::Gibbs; R = nothing, precision = false,
                     tol = 1e-8, maxiter = 200, init = nothing)
    c, reg = setup(prob, f.prior, R)
    rngs = chain_generators(alg)
    s = normalization(c, f.τs)                          # chains in normalized units (`utils/scaling.jl`)
    cn = normalize_cache(c, s)
    starts = [normalized_start(x, s) for x in
              gibbs_starts(init, alg.nchains, alg.rng, c, prob, f, R, tol, maxiter, nothing, nothing)]
    τnspec0 = noise_spec(f.τn, R)
    τnspec = normalized_noise(τnspec0, s)
    draws = run_chains(rngs, starts) do rng, start
        ard_gibbs_solve(alg, cn, reg, τnspec, start, rng)
    end
    F = field(eltype(c))
    U0 = Matrix{eltype(c)}(first(starts).u)
    return ard_solution(prob, τnspec0, draws, s, alg.burnin + alg.nsamples * alg.thin,
                        size(apply!(smoothing_buffer(reg.L, U0), reg.L, U0)), prior_factor(F, 2.0) / misfit_factor(F))
end

# τᵢ ~ Gamma(aᵢ + k/2, b + φ |vᵢ|²), aᵢ = 1 (`HYPER_A_ARD`), in place (full conditional of the element-wise precisions)
function draw_elementwise_precision!(rng, τ, F::Field, V)
    α = HYPER_A_ARD + prior_dimension(F) / 2
    φ = prior_factor(F, 2.0)
    for i in eachindex(τ, V)
        τ[i] = rand_gamma(rng, α, HYPER_B + φ * abs2(V[i]))
    end
    return τ
end

# Function barrier (see `ir_solve`)
function ard_gibbs_solve(alg, c, reg, τnspec, start, rng)
    F = field(eltype(c))
    N = ndata(c)
    T = eltype(c)
    size(start.u) == (c.nu, c.ns) ||
        throw(DimensionMismatch("initial solution of size $(size(start.u)), expected ($(c.nu), $(c.ns))"))
    sys = linear_system(c, reg.L)
    U = Matrix{T}(start.u)
    μ = similar(U)
    Vbuf = smoothing_buffer(reg.L, U)
    τ = elementwise_precision(F, apply!(Vbuf, reg.L, U))
    τn = initial_gibbs_noise(τnspec, start)
    D = similar(τ)
    scale = prior_factor(F, 2.0) / misfit_factor(F)          # Λ = φ τ / (c τn)

    n = alg.nsamples
    Uc = Array{T}(undef, c.nu, c.ns, n)
    τnc = Vector{Float64}(undef, n)
    τsc = Matrix{Float64}(undef, length(τ), n)
    niter = alg.burnin + n * alg.thin
    k = 0
    for it in 1:niter
        draw_elementwise_precision!(rng, τ, F, apply!(Vbuf, reg.L, U))
        τn = draw_noise(τnspec, rng, F, N, residual_norm2!(sys, U), τn)
        D .= scale .* τ ./ τn
        weighted_solve!(μ, sys, D)
        U = draw_conditional(rng, sys, D, τn, μ)
        if it > alg.burnin && (it - alg.burnin) % alg.thin == 0
            k += 1
            Uc[:, :, k] = U
            τnc[k] = τn
            τsc[:, k] = vec(τ)
        end
    end
    return ChainDraws(Uc, τnc, τsc, zeros(0, n), ShapeSampler[])
end

# Solution of the element-wise sampler from the draws of its chains (`dims`: layout of L u)
function ard_solution(prob, τnspec, draws, s, niter, dims, scale)
    m = length(draws)
    Uc, τnc, τsc, qc = physical_draws(τnspec, pooled_draws(draws)..., 2, s)
    dτn = chain_diagnostics(chain_columns(draws, d -> d.τn))
    dτs = [chain_diagnostics(chain_columns(draws, d -> d.τs[i, :])) for i in axes(τsc, 1)]
    rows(X) = [view(X, i, :) for i in axes(X, 1)]
    layout(x) = reshape(x, dims)
    hyper = (τn = median(τnc), τs = layout(median.(rows(τsc))),
             rhat_τn = dτn.rhat, rhat_τs = layout([d.rhat for d in dτs]),
             ess_τn = dτn.ess, ess_τs = layout([d.ess for d in dτs]),
             geweke_τn = dτn.z, geweke_τs = layout([d.z for d in dτs]))
    converged = !(τnspec isa Estimated) || chain_converged(m, dτn)
    λ = layout([median(scale .* view(τsc, i, :) ./ τnc) for i in axes(τsc, 1)])
    return InverseSolution(output_shape(prob, chain_median(Uc)), λ, hyper, niter, converged,
                           Float64[], nothing, MCMCPosterior(Uc, τnc, τsc, qc, m))
end

# Function barrier (see `ir_solve`); u drawn from the Gaussian approximation at the mode (MSSP 2018)
function gibbs_solve(::ModeApproximation, f, alg, c, reg, τnspec, start, rng, inner_tol, inner_maxiter)
    F = field(eltype(c))
    N = ndata(c)
    G = ngroups(reg)
    T = eltype(c)
    q = Float64[shape(t) for t in reg.terms]

    size(start.u) == (c.nu, c.ns) ||
        throw(DimensionMismatch("initial solution of size $(size(start.u)), expected ($(c.nu), $(c.ns))"))
    sys = linear_system(c, reg.L)
    U = Matrix{T}(start.u)
    Umode = copy(U)
    Vbuf = smoothing_buffer(reg.L, U)
    V = apply!(Vbuf, reg.L, U)
    τn = initial_gibbs_noise(τnspec, start)
    τs = initial_signal_precision(f.τs, [signal_precision(F, view(V, reg.rows[g], :), q[g]) for g in 1:G], G)
    ε = dampings(reg, V)
    samplers = [ShapeSampler(alg.leapfrog) for _ in 1:G]

    n = alg.nsamples
    Uc = Array{T}(undef, c.nu, c.ns, n)
    τnc = Vector{Float64}(undef, n)
    τsc = Matrix{Float64}(undef, G, n)
    qc = Matrix{Float64}(undef, G, n)
    niter = alg.burnin + n * alg.thin
    k = 0
    for it in 1:niter
        adapt = it <= alg.burnin
        V = apply!(Vbuf, reg.L, U)
        for g in 1:G
            v = view(V, reg.rows[g], :)
            q[g] = draw_shape(f.q, rng, samplers[g], F, q[g], v, τs[g], f.shape_bounds, adapt, it)
            τs[g] = draw_signal(f.τs, rng, F, v, q[g], τs[g])
        end
        τn = draw_noise(τnspec, rng, F, N, residual_norm2!(sys, U), τn)

        regq = with_terms(reg, with_shapes(reg.terms, q))
        st = reweighting(sys, regq, Additive(f.prior, τs ./ τn), Umode, ε; tol = inner_tol, maxiter = inner_maxiter)
        Umode = st.U
        U = draw_conditional(rng, sys, st.D, τn, Umode)

        if !adapt && (it - alg.burnin) % alg.thin == 0
            k += 1
            Uc[:, :, k] = U
            τnc[k] = τn
            τsc[:, k] = τs
            qc[:, k] = q
        end
    end
    return ChainDraws(Uc, τnc, τsc, qc, samplers)
end

# Exact sampler (`ScaleMixture`) -------------------------------------------------------------------
#
# For 0 < q ≤ 2 (α = q/2 ≤ 1), t ↦ exp(-t^α) is completely monotone, hence (Bernstein) the Laplace
# transform of the positive stable distribution of index α: exp(-t^α) = ∫ e^{-ts} f_α(s) ds. With
# t = κ|v|², κ = (φτs)^{2/q}, the prior of a component is a mixture of Gaussian kernels in |v|²,
# valid for real and circular complex data (West 1987; Polson, Scott & Windle 2014):
#     exp(-φ τs |v|^q) = ∫ exp(-σ |v|²) g(σ) dσ,   σ = κ s,   g: density of (φτs)^{1/α} S_α.
# Full conditionals: σᵢ | vᵢ ∝ exp(-σᵢ |vᵢ|²) g(σᵢ), exponentially tilted stable (`log_tilted_stable`;
# for q = 1, wᵢ = 2σᵢ ~ IG(τs/|vᵢ|, τs²), Park & Casella 2008, Kyung et al. 2010); given σ, the prior
# of v is Gaussian, ∝ exp(-Σ σᵢ |vᵢ|²), so that u ~ N(μ_σ, (τn A_σ)⁻¹), A_σ = Hᴴ H + Lᴴ D_σ L,
# c τn D_σ = σ. Gaussian groups (q = 2): σ = φ τs, no latent variable. Order of an iteration:
# (q, τs) | u jointly (τs integrated out of the draw of q), a scale move of (u_g, τs_g) for each group,
# τn | u (latent variables integrated out of these steps), then σ | u, τs, q and u | σ, τn — the block
# (σ, u) leaves p(u, σ | q, τs, τn) invariant.

# Shapes accepted by the exact sampler: 0 < q ≤ 2 (fixed shapes, or estimated within bounds ≤ 2)
function check_mixture_shapes(f::Bayesian, q)
    ok = all(x -> 0 < x <= 2, q) && (f.q isa Fixed || f.shape_bounds[2] <= 2)
    ok || throw(ArgumentError("`Gibbs(u_step = ScaleMixture())` requires shapes 0 < q ≤ 2 (and `shape_bounds` within ]0, 2] for estimated shapes), got q = $q, bounds $(f.shape_bounds)"))
    return nothing
end

check_u_step(::ModeApproximation, f, reg) = nothing
check_u_step(::ScaleMixture, f, reg) = check_mixture_shapes(f, Float64[shape(t) for t in reg.terms])

# Bound on log σ: keeps D finite for the near-zero components of small shapes (σ ≈ e^{600} pins vᵢ to ≈ 0)
const LOG_LATENT_MAX = 600.0

# Weights D of the exact Gaussian full conditional of u (layout of L U), latent precisions drawn in place
function mixture_weights!(rng, D, F::Field, reg, V, τs, τn, q)
    c = misfit_factor(F)
    for g in eachindex(q)
        Dg, Vg = view(D, reg.rows[g], :), view(V, reg.rows[g], :)
        cg = prior_factor(F, q[g]) * τs[g]                 # prior energy cg |vᵢ|^q
        if q[g] == 2
            fill!(Dg, cg / (c * τn))
        elseif q[g] == 1                                   # σ = w/2, w ~ IG(cg/|v|, cg²)
            for i in eachindex(Dg, Vg)
                Dg[i] = rand_invgauss(rng, cg / abs(Vg[i]), cg^2) / (2c * τn)
            end
        else
            α = q[g] / 2
            for i in eachindex(Dg, Vg)
                lσ = log_tilted_stable(rng, α, cg, abs2(Vg[i]))
                Dg[i] = exp(min(lσ, LOG_LATENT_MAX)) / (c * τn)
            end
        end
    end
    return D
end

# Shapes of the exact sampler: with an estimated signal precision, (q, τs) are drawn jointly given u —
# q from its full conditional with τs integrated out (`collapsed_hmc_shape!`), then τs | q, u
draw_mixture_shape(qspec, τspec, rng, s, F, q, v, τ, bounds, adapt, it) =
    draw_shape(qspec, rng, s, F, q, v, τ, bounds, adapt, it)
draw_mixture_shape(::Estimated, ::Estimated, rng, s, F, q, v, τ, bounds, adapt, it) =
    collapsed_hmc_shape!(rng, s, F, q, v, bounds; adapt, iteration = it)

# Scale moves (generalized Gibbs step, Liu & Sabatti, Biometrika 2000) ---------------------------------
#
# Group of transformations of (u_g, τs_g), t > 0: u_g → t u_g, τs_g → t^{-q} τs_g, under which the
# prior energy φ τs_g ‖L_g u_g‖_q^q is invariant. Drawing t from π(γ_t(x)) |J_t| dt/t (dt/t: Haar
# measure of the multiplicative group) leaves the posterior invariant. With d_g the real dimension
# of u_g (k × number of entries), M_g the number of components of v_g, |J_t| = t^{d_g - q} and,
# from the likelihood, the prior normalization τs^{kM_g/q} and the Gamma(a, b) hyperprior, the
# density of s = log t (Haar measure ds) is
#     log p(s) = -c τn ‖y - H u(eˢ)‖² - b τs e^{-qs} + (d_g - k M_g - q a) s,
# where ‖y - H u(t)‖² = A t² + B t + C (u(t): u with u_g scaled) is evaluated at t = 0, 1, 2. It moves u
# and τs along the ridge of the centred parameterization, where alternating draws only creep.
# The moves need disjoint regions u_g (one per group); otherwise they are skipped.

# Rows of the unknown acted on by each group (regions); `nothing` if two groups share a row
scale_regions(::IdentitySmoothing, rows) = disjoint_regions(rows)
function scale_regions(S::MatrixSmoothing, rows)
    Lt = sparse(S.L')                                      # columns of Lᵀ = rows of L
    return disjoint_regions([sort!(unique(reduce(vcat, [rowvals(Lt)[nzrange(Lt, i)] for i in r]; init = Int[]))) for r in rows])
end
disjoint_regions(regions) =
    sum(length, regions) == length(unique(reduce(vcat, regions; init = Int[]))) ? regions : nothing

scale_moves(::Estimated, regions) = regions !== nothing
scale_moves(τspec, regions) = false                         # fixed signal precisions: no move

"""
    scale_move!(rng, U, sys, F, rows, M, τ, q, τn)

Scale move of the exact Gibbs sampler ([`ScaleMixture`](@ref)): draws `t > 0` and applies `u_g → t u_g`, `τs_g → t^(-q) τs_g` (generalized Gibbs step of Liu & Sabatti, Biometrika 2000), `s = log t` being drawn by [`slice_sample`](@ref) from

    log p(s) = -c τn ‖y - H u(eˢ)‖² - b τs e^(-qs) + (d_g - k M_g - q a) s

**Inputs**
- `rng` - `AbstractRNG`: random number generator
- `U` - `AbstractMatrix`: unknown (`nu × ns`), modified in place
- `sys` - linear system of the whitened problem (residuals)
- `F` - `Field`: `RealField()` or `ComplexField()`
- `rows` - `AbstractVector{Int}`: rows of `U` of the group (region)
- `M` - `Integer`: number of components of `v_g = L_g u_g`
- `τ` - `Real`: signal precision of the group
- `q` - `Real`: shape parameter of the group
- `τn` - `Real`: noise precision

**Outputs**
- `τ` - `Float64`: new signal precision

**References**
- J. S. Liu, C. Sabatti. Generalised Gibbs sampler and multigrid Monte Carlo for Bayesian computation. *Biometrika*, 87(2):353–369, 2000. [doi:10.1093/biomet/87.2.353](https://doi.org/10.1093/biomet/87.2.353)
- R. M. Neal. Slice sampling. *The Annals of Statistics*, 31(3):705–767, 2003. [doi:10.1214/aos/1056562461](https://doi.org/10.1214/aos/1056562461)
"""
function scale_move!(rng, U, sys, F::Field, rows, M, τ, q, τn)
    Ug = U[rows, :]
    all(iszero, Ug) && return Float64(τ)
    r1 = residual_norm2!(sys, U)
    U[rows, :] .= 0
    r0 = residual_norm2!(sys, U)
    U[rows, :] .= 2 .* Ug
    r2 = residual_norm2!(sys, U)
    A = max((r2 - 2 * r1 + r0) / 2, 0.0)
    B = r1 - r0 - A
    k, c = prior_dimension(F), misfit_factor(F)
    κ = k * length(Ug) - k * M - q * HYPER_A
    logp(s) = -c * τn * (A * exp(2s) + B * exp(s) + r0) - HYPER_B * τ * exp(-q * s) + κ * s
    s = slice_sample(rng, logp, 0.0, 0.5)
    U[rows, :] .= exp(s) .* Ug
    return Float64(τ * exp(-q * s))
end

# Function barrier (see `ir_solve`); u drawn exactly by data augmentation
function gibbs_solve(::ScaleMixture, f, alg, c, reg, τnspec, start, rng, inner_tol, inner_maxiter)
    F = field(eltype(c))
    N = ndata(c)
    G = ngroups(reg)
    T = eltype(c)
    q = Float64[shape(t) for t in reg.terms]

    size(start.u) == (c.nu, c.ns) ||
        throw(DimensionMismatch("initial solution of size $(size(start.u)), expected ($(c.nu), $(c.ns))"))
    sys = linear_system(c, reg.L)
    U = Matrix{T}(start.u)
    μ = similar(U)
    Vbuf = smoothing_buffer(reg.L, U)
    V = apply!(Vbuf, reg.L, U)
    τn = initial_gibbs_noise(τnspec, start)
    τs = initial_signal_precision(f.τs, [signal_precision(F, view(V, reg.rows[g], :), q[g]) for g in 1:G], G)
    D = zeros(Float64, size(V))
    samplers = [ShapeSampler(alg.leapfrog) for _ in 1:G]
    regions = scale_regions(reg.L, reg.rows)

    n = alg.nsamples
    Uc = Array{T}(undef, c.nu, c.ns, n)
    τnc = Vector{Float64}(undef, n)
    τsc = Matrix{Float64}(undef, G, n)
    qc = Matrix{Float64}(undef, G, n)
    niter = alg.burnin + n * alg.thin
    k = 0
    for it in 1:niter
        adapt = it <= alg.burnin
        V = apply!(Vbuf, reg.L, U)
        for g in 1:G
            v = view(V, reg.rows[g], :)
            q[g] = draw_mixture_shape(f.q, f.τs, rng, samplers[g], F, q[g], v, τs[g], f.shape_bounds, adapt, it)
            τs[g] = draw_signal(f.τs, rng, F, v, q[g], τs[g])
        end
        if scale_moves(f.τs, regions)
            for g in 1:G
                τs[g] = scale_move!(rng, U, sys, F, regions[g], length(reg.rows[g]) * size(U, 2), τs[g], q[g], τn)
            end
            V = apply!(Vbuf, reg.L, U)
        end
        τn = draw_noise(τnspec, rng, F, N, residual_norm2!(sys, U), τn)
        mixture_weights!(rng, D, F, reg, V, τs, τn, q)
        weighted_solve!(μ, sys, D)
        U = draw_conditional(rng, sys, D, τn, μ)
        if !adapt && (it - alg.burnin) % alg.thin == 0
            k += 1
            Uc[:, :, k] = U
            τnc[k] = τn
            τsc[:, k] = τs
            qc[:, k] = q
        end
    end
    return ChainDraws(Uc, τnc, τsc, qc, samplers)
end

# Solution from the draws of the chains: medians of the pooled draws in the units of the problem, diagnostics of the chains in normalized units (they do not depend on the units, whereas τs_g / s_u^(q_g) mixes the draws of τs_g and q_g)
function gibbs_solution(prob, f, τnspec, draws, s, niter)
    m = length(draws)
    Uc, τnc, τsc, qc = physical_draws(τnspec, pooled_draws(draws)..., s)
    G = size(τsc, 1)
    dτn = chain_diagnostics(chain_columns(draws, d -> d.τn))
    dτs = [chain_diagnostics(chain_columns(draws, d -> d.τs[g, :])) for g in 1:G]
    dq = [chain_diagnostics(chain_columns(draws, d -> d.q[g, :])) for g in 1:G]
    sampled = vcat(τnspec isa Estimated ? [dτn] : typeof(dτn)[],
                   f.τs isa Estimated ? dτs : typeof(dτn)[],
                   f.q isa Estimated ? dq : typeof(dτn)[])
    converged = all(d -> chain_converged(m, d), sampled)
    rows(X) = [view(X, g, :) for g in 1:G]
    hyper = (τn = median(τnc), τs = median.(rows(τsc)), q = median.(rows(qc)),
             rhat_τn = dτn.rhat, rhat_τs = [d.rhat for d in dτs], rhat_q = [d.rhat for d in dq],
             ess_τn = dτn.ess, ess_τs = [d.ess for d in dτs], ess_q = [d.ess for d in dq],
             geweke_τn = dτn.z, geweke_τs = [d.z for d in dτs], geweke_q = [d.z for d in dq],
             acceptance_q = [sum(acceptance_rate(d.samplers[g]) for d in draws) / m for g in 1:G])
    λ = [median(view(τsc, g, :) ./ τnc) for g in 1:G]
    return InverseSolution(output_shape(prob, chain_median(Uc)), λ, hyper, niter, converged, Float64[], nothing,
                           MCMCPosterior(Uc, τnc, τsc, qc, m))
end

# Convergence warning (one per call to `solve`, gathered over the frequencies) ---------------------

# Hyperparameters whose chains are checked: all for `Lq` priors, τn only for `ARD` priors (the
# heavy-tailed chains of the precisions of irrelevant components are not tested)
checked_hyperparameters(::Bayesian) = (:τn, :τs, :q)
checked_hyperparameters(::Bayesian{<:ARDPrior}) = (:τn,)

# Samples (columns) where a diagnostic fails: `x` is a scalar, a vector (one value per group, or per
# frequency for a scalar hyperparameter) or a `G × nf` matrix; NaN (fixed hyperparameters) is ignored
failing_samples(x::Real, nf, bad) = failing_samples([x], nf, bad)
failing_samples(x::AbstractArray, nf, bad) =
    [any(v -> isfinite(v) && bad(v), col) for col in eachcol(reshape(x, :, nf))]

function warn_chains(sol, f, m)
    h = sol.hyper
    nf = haskey(h, :converged) ? length(h.converged) : 1         # frequency-by-frequency resolution
    tests = (m > 1 ? ("R̂ > $RHAT_MAX", "rhat_", r -> r > RHAT_MAX) :
                     ("Geweke |z| > $GEWEKE_MAX", "geweke_", z -> abs(z) > GEWEKE_MAX),
             ("ESS < $ESS_MIN", "ess_", e -> e < ESS_MIN))
    msgs = String[]
    for (label, prefix, bad) in tests
        names, failing = String[], falses(nf)
        for p in checked_hyperparameters(f)
            k = Symbol(prefix, p)
            haskey(h, k) || continue
            fl = failing_samples(h[k], nf, bad)
            any(fl) && push!(names, string(p))
            failing .|= fl
        end
        isempty(names) || push!(msgs, "$label for $(join(names, ", "))" * (nf > 1 ? " ($(count(failing)) of $nf samples)" : ""))
    end
    isempty(msgs) || @warn "Gibbs sampler: $(join(msgs, "; ")). Lengthen the chains (`burnin`, `nsamples`), check their traces (`sol.posterior`) and compare their starting points (`init`)."
    return sol
end
