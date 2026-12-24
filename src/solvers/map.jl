# Optimal Bayesian regularization — MAP solver (Aucejo & De Smet, MSSP 2019) ------------

# Estimated or fixed hyperparameters ---------------------------------------------------------
#
# Each update dispatches on the specification given in `Bayesian`: `Estimated()` → mode of the full conditional distribution, number → kept at its value.
# Initialization (MAP of the standard formulation with a single parameter λ0, then most probable precisions given λ0 — marginal likelihood, Pereira et al.): τn = N / yᴴ(I + H (Lᴴλ0WL)⁻¹ Hᴴ)⁻¹ y,   τs_g = λ0 c τn / φ_g
# Default noise precision: estimated when R is not provided, 1 (R is the exact noise covariance) when it is.
noise_spec(::Nothing, ::Nothing) = Estimated()
noise_spec(::Nothing, R) = 1.0
noise_spec(τn, R) = τn

# (D = λ0 W: weights of the standard formulation)
initial_noise_precision(::Estimated, sys, D, N) =
    N / marginal_quadratic(sys.c, weighted_solve!(Matrix{eltype(sys.c)}(undef, sys.c.nu, sys.c.ns), sys, D))
initial_noise_precision(τ::Real, sys, D, N) = float(τ)

initial_signal_precision(::Estimated, τ0, G) = collect(float.(τ0))
initial_signal_precision(τ::Real, τ0, G) = fill(float(τ), G)
function initial_signal_precision(τ::AbstractVector{<:Real}, τ0, G)
    length(τ) == G || throw(DimensionMismatch("$(length(τ)) signal precisions for $G groups"))
    return float.(collect(τ))
end

update_shape(::Estimated, F, v, τ, q, bounds) = optimal_shape(F, v, τ, bounds)
update_shape(::Fixed, F, v, τ, q, bounds) = q

update_signal_precision(::Estimated, F, v, q, τ) = signal_precision(F, v, q)
# fixed τs (one value for all groups, or one per group): kept at its initial value
update_signal_precision(::Union{Real,AbstractVector{<:Real}}, F, v, q, τ) = τ

update_noise_precision(::Estimated, F, N, r2) = noise_precision(F, N, r2)
update_noise_precision(τ::Real, F, N, r2) = float(τ)

"""
    solve_joint(prob, f::Bayesian, MAP(); R = nothing, precision = false, tol = 1e-8, maxiter = 100, inner_tol = 1e-8, inner_maxiter = 100, init = nothing, trace = false)

Optimal Bayesian regularization: MAP of the hierarchical model, alternating the updates of `q_g`, `τs_g`, `τn` (those marked `Estimated()`) and of `u` (IR algorithm). The problem is solved in normalized units (see [`normalization`](@ref)): the result does not depend on the units of `y` and `H`. The posterior has several local modes: the result depends on the initial solution (`init`) and on the initial shapes given by the prior.

**Inputs**
- `prob` - `InverseProblem`: inverse problem
- `f` - `Bayesian`: Bayesian formulation
- `R` - noise covariance (see [`solve`](@ref)), `nothing` if not provided
- `precision` - `Bool`: also return the posterior precision `τn (H̃ᴴH̃ + LᴴDL)` of the Gaussian approximation at the MAP (`H̃ = R^{-1/2} H`) and the posterior model (see [`solve`](@ref))
- `tol` - `Real`: tolerance on the relative `ℓ1` variation of `u` (outer loop)
- `maxiter` - `Integer`: maximum number of outer iterations
- `inner_tol` - `Real`: tolerance of the IR algorithm (u-step)
- `inner_maxiter` - `Integer`: maximum number of IR iterations
- `init` - `Nothing`, `Real`, `ParameterChoice` or `AbstractMatrix`: rule for the initial single-parameter solution — by default `LCurve()` (heuristic value for a sparse operator) —, or initial field `u` (the `InverseSolution` given to [`solve`](@ref)), from which the alternate updates start directly. A solution that is too regularized can lead to the degenerate mode `u ≈ 0`: compare several starting points

**Outputs**
- `sol` - `InverseSolution`: MAP estimate, regularization parameters `λ_g = τs_g/τn` of the MAP in `u` — `½‖y - Hu‖²_R + Σ_g (λ_g/q_g)‖L_g u_g‖_q^q` for real data,`‖y - Hu‖²_R + Σ_g λ_g ‖L_g u_g‖_q^q` for complex data —, hyperparameters `(τn, τs, q)` in `sol.hyper`, convergence information and, if requested, posterior precision
"""
function solve_joint(prob::InverseProblem, f::Bayesian, ::MAP; R = nothing, precision = false, tol = 1e-8, maxiter = 100, inner_tol = 1e-8, inner_maxiter = 100, init = nothing, trace = false)
    c, reg = setup(prob, f.prior, R)
    s = normalization(c, f.τs)
    cn = normalize_cache(c, s)                       # resolution in normalized units (`utils/scaling.jl`)
    return map_solve(prob, f, cn, c, s, reg, noise_spec(f.τn, R), posterior_request(precision),
                     tol, maxiter, inner_tol, inner_maxiter, map_init(starting_point(init, c), cn, reg, s), recorder(trace))
end

# Initial single-parameter solution, in normalized units: parameters of the Tikhonov solution and of the IR fixed point started from it. L-curve by default, heuristic value for sparse operators (no SVD available); the value given by the user is that of the original problem, whose conversion depends on the shape of each group.
map_init(rule::ParameterChoice, c, reg, s) = (normalized_parameter(rule, s), normalized_parameter(rule, s))
map_init(::Nothing, c, reg, s) = (LCurve(), LCurve())
function map_init(::Nothing, c::SparseCache, reg, s)
    λ = select_parameter(Heuristic(), c, reg.L, ones(real(eltype(c)), reg.nout, c.ns))
    return (λ, λ)
end
map_init(λ::Real, c, reg, s) = (normalized_parameter(λ, s), [normalized_parameter(λ, s, shape(t)) for t in reg.terms])
map_init(U::AbstractMatrix, c, reg, s) = normalized_unknown(U, s)

# Starting point of the alternate updates: `U`, weights `D`, damping `ε` of the groups and signal precisions `τs`.
# Single-parameter problem: IR fixed point started from the Tikhonov solution, then most probable precisions given λ0.
function map_start(init::Tuple, f, sys, reg, τnspec, q, tol, maxiter)
    c = sys.c
    F = field(eltype(c))
    U0 = initial_solution(sys, reg, init[1])[1]
    ε = dampings(reg, apply(reg.L, U0))
    st = reweighting(sys, reg, Additive(f.prior, init[2]), U0, ε; tol, maxiter)
    τn = initial_noise_precision(τnspec, sys, st.D, ndata(c))
    τs = initial_signal_precision(f.τs, [group_parameter(st.λ, g) * misfit_factor(F) * τn / prior_factor(F, q[g]) for g in eachindex(q)], ngroups(reg))
    return (; U = st.U, D = st.D, ε, τn, τs)
end

# Field given by the user: modes of the full conditionals of the precisions given `U` and the shapes of the prior, as for the Gibbs sampler
function map_start(U::AbstractMatrix, f, sys, reg, τnspec, q, tol, maxiter)
    c = sys.c
    F = field(eltype(c))
    V = apply(reg.L, U)
    ε = dampings(reg, V)
    τn = update_noise_precision(τnspec, F, ndata(c), residual_norm2!(sys, U))
    τs = initial_signal_precision(f.τs, [signal_precision(F, view(V, reg.rows[g], :), q[g]) for g in eachindex(q)], ngroups(reg))
    W = zeros(real(eltype(c)), reg.nout, c.ns)
    reweight!(W, zeros(real(eltype(c)), ngroups(reg)), reg, V, ε)
    D = scale_weights!(similar(W), W, u_step_parameters(F, τs, τn, q), reg)
    return (; U, D, ε, τn, τs)
end

# Function barrier (see `ir_solve`); `c`: cache of the normalized problem, `c0`: cache of the original one, `s`: scales
function map_solve(prob, f, c, c0, s, reg, τnspec0, request, tol, maxiter, inner_tol, inner_maxiter, init, rec)
    τnspec = normalized_noise(τnspec0, s)
    F = field(eltype(c))
    q = Float64[shape(t) for t in reg.terms]
    N = ndata(c)

    sys = linear_system(c, reg.L)
    U, D, ε, τn, τs = map_start(init, f, sys, reg, τnspec, q, inner_tol, inner_maxiter)

    W = zeros(real(eltype(c)), reg.nout, c.ns)
    Vbuf = smoothing_buffer(reg.L, U)
    history = sizehint!(Float64[], maxiter)
    converged = false
    for _ in 1:maxiter
        V = apply!(Vbuf, reg.L, U)
        for g in eachindex(reg.rows)
            v = view(V, reg.rows[g], :)
            q[g] = update_shape(f.q, F, v, τs[g], q[g], f.shape_bounds)
            τs[g] = update_signal_precision(f.τs, F, v, q[g], τs[g])
        end
        τn = update_noise_precision(τnspec, F, N, residual_norm2!(sys, U))
        λu = u_step_parameters(F, τs, τn, q)

        regq = with_terms(reg, with_shapes(reg.terms, q))
        inner = reweighting(sys, regq, Additive(f.prior, λu), U, ε;
                            tol = inner_tol, maxiter = inner_maxiter)
        crit = relative_change(inner.U, U)
        push!(history, crit)
        U, W, D = inner.U, inner.W, inner.D
        record!(rec, sys, regq, U, τs ./ τn, τn, τs, q)
        if crit < tol
            converged = true
            break
        end
    end
    # back to the units of the problem
    τn, τs = physical_noise(τnspec0, τn, s), physical_signal(τs, q, s)
    Q, post = posterior_output(request, c0, reg.L, physical_weights(D, s), τn)
    hyper = (τn = τn, τs = τs, q = q)
    return InverseSolution(output_shape(prob, physical_unknown(U, s)), τs ./ τn, hyper, length(history), converged, history, Q, post, solver_weights(reg, W, u_step_parameters(F, τs, τn, q), q, s), solver_trace(rec, reg, s))
end


# MAP in u, with λ_g = τs_g / τn:
#     real:    ½‖y - Hu‖²_R + Σ_g (λ_g/q_g) ‖L_g u_g‖_q^q
#     complex:  ‖y - Hu‖²_R + Σ_g  λ_g      ‖L_g u_g‖_q^q
# solved by the IR algorithm as ‖y - Hu‖²_R + Σ_g λu_g ‖L_g u_g‖_q^q, with
#     λu_g = φ_g τs_g / (c τn)  (= 2λ_g/q_g real, λ_g complex)
u_step_parameters(F::Field, τs, τn, q) =
    [prior_factor(F, qg) * τsg / (misfit_factor(F) * τn) for (τsg, qg) in zip(τs, q)]
