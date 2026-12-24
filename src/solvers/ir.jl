# Iteratively Reweighted (IR) fixed point, shared by the additive and multiplicative formulations (and by the u-step of the Bayesian MAP).
# At iteration k + 1, with V = L u⁽ᵏ⁾:
#   1. local weights W_g (first-order optimality condition) and penalties P_g = R_g(V_g)
#   2. regularization parameter(s) λ  (dispatch on formulation)
#   3. u⁽ᵏ⁺¹⁾ = (Hᴴ H + Lᴴ λW L)⁻¹ Hᴴ y (dispatch on H and L)

# Regularization parameters -------------------------------------------------------------

"""
    regularization_parameter(formulation, sys, R, U, W, P)

Regularization parameter(s) at the next IR iteration (dispatch on the formulation).

**Inputs**
- `formulation` - `Additive` or `Multiplicative`: formulation of the problem
- `sys` - `DenseSystem` or `BlockSystem`: linear system of the whitened problem
- `R` - `Regularization`: assembled regularization
- `U` - `AbstractMatrix`: current iterate (`nu × ns`)
- `W` - `AbstractMatrix{<:Real}`: IR weights (size of `L U`)
- `P` - `AbstractVector{<:Real}`: penalties `R_g(L_g U_g)` of the groups

**Outputs**
- `λ` - `Real` or `Vector{<:Real}`: regularization parameter, or one per group (additive multi-parameter, MPMR)
"""
regularization_parameter(f::Additive{<:Any,<:Real}, sys, R, U, W, P) = f.λ
regularization_parameter(f::Additive{<:Any,<:AbstractVector}, sys, R, U, W, P) = f.λ
regularization_parameter(f::Additive{<:Any,<:ParameterChoice}, sys, R, U, W, P) = select_parameter(spectral_rule(f.λ, R, U, W), sys.c, R.L, W)

# OMR: α = ‖y - Hu‖² / Σ_g R_g
regularization_parameter(::Multiplicative{<:Any,SumCoupling}, sys, R, U, W, P) = residual_norm2!(sys, U) / sum(P)

# MPMR: α_g = ‖y - Hu‖² / R_g
regularization_parameter(::Multiplicative{<:Any,ProductCoupling}, sys, R, U, W, P) = residual_norm2!(sys, U) ./ P

scale_weights!(D, W, λ::Real, R) = (D .= λ .* W)

function scale_weights!(D, W, λ::AbstractVector, R)
    length(λ) == ngroups(R) ||
        throw(DimensionMismatch("$(length(λ)) regularization parameters for $(ngroups(R)) groups"))
    for g in eachindex(R.rows)
        rows = R.rows[g]
        @views D[rows, :] .= λ[g] .* W[rows, :]
    end
    return D
end

# Fixed-point loop ---------------------------------------------------------------------------
"""
    relative_change(Unew, U)

Stopping criterion: relative `ℓ1` variation `‖Unew - U‖₁ / ‖U‖₁` (computed without temporary array).

**Inputs**
- `Unew` - `AbstractArray`: new iterate
- `U` - `AbstractArray`: previous iterate

**Outputs**
- `δ` - `Real`: relative variation
"""
function relative_change(Unew, U)
    num = zero(real(eltype(U)))
    den = zero(num)
    @inbounds for i in eachindex(U, Unew)
        num += abs(Unew[i] - U[i])
        den += abs(U[i])
    end
    return num / max(den, floatmin(den))
end

"""
    reweighting(sys, R, formulation, U, ε; tol, maxiter, rec = NoTrace())

Iteratively Reweighted (IR) fixed point started from `U`. The stopping criterion is the relative `ℓ1` variation of the solution between two iterations. All the buffers (weights, `L U`, iterates) are allocated once; the linear solves use the workspace of `sys`.

**Inputs**
- `sys` - `DenseSystem` or `BlockSystem`: linear system of the whitened problem
- `R` - `Regularization`: assembled regularization
- `formulation` - `Additive` or `Multiplicative`: rule updating the regularization parameter
- `U` - `AbstractMatrix`: starting point (`nu × ns`), not modified
- `ε` - `AbstractVector{<:Real}`: damping parameter of each group
- `tol` - `Real`: tolerance of the stopping criterion
- `maxiter` - `Integer`: maximum number of iterations
- `rec` - `NoTrace` or `TraceRecorder`: recorder of the iterations

**Outputs**
- `st` - `NamedTuple`: `U` (solution), `λ` (regularization parameter(s)), `W` (weights), `D`
  (scaled weights `λ W` of the last linear solve), `converged`, `history`
"""
function reweighting(sys, R::Regularization, f::Formulation, U, ε; tol, maxiter, rec::Recorder = NoTrace())
    maxiter >= 1 || throw(ArgumentError("maxiter must be ≥ 1"))
    c = sys.c
    T = real(eltype(c))
    W = zeros(T, R.nout, c.ns)
    D = similar(W)
    P = zeros(T, ngroups(R))
    V = smoothing_buffer(R.L, U)
    U = copy(U)
    Unew = similar(U)
    history = sizehint!(Float64[], maxiter)
    local λ
    converged = false
    for _ in 1:maxiter
        reweight!(W, P, R, apply!(V, R.L, U), ε)
        λ = regularization_parameter(f, sys, R, U, W, P)
        scale_weights!(D, W, λ, R)
        weighted_solve!(Unew, sys, D)
        crit = relative_change(Unew, U)
        push!(history, crit)
        U, Unew = Unew, U
        record!(rec, sys, R, U, λ)
        if crit < tol
            converged = true
            break
        end
    end
    return (; U, λ, W, D, converged, history)
end

"""
    initial_solution(sys, R, init)

Initial solution: Tikhonov solution `(Hᴴ H + α0 Lᴴ L)⁻¹ Hᴴ y`, or the given field.

**Inputs**
- `sys` - `DenseSystem` or `BlockSystem`: linear system of the whitened problem
- `R` - `Regularization`: assembled regularization
- `init` - `Real`, `ParameterChoice` or `AbstractMatrix`: initial regularization parameter, rule selecting it, or initial solution (`nu × ns`, see `starting_point`)

**Outputs**
- `U0` - `Matrix`: initial solution (`nu × ns`)
- `α0` - `Real` or `Nothing`: initial regularization parameter (`nothing` for a given field)
"""
function initial_solution(sys, R::Regularization, init)
    c = sys.c
    W = ones(real(eltype(c)), R.nout, c.ns)
    α0 = select_parameter(init, c, R.L, W)
    U0 = weighted_solve!(Matrix{eltype(c)}(undef, c.nu, c.ns), sys, α0 .* W)
    return U0, α0
end
initial_solution(sys, R::Regularization, U0::AbstractMatrix) = (U0, nothing)

# Keyword `init` of the IR, MAP and element-wise algorithms: a solution given by the user has been checked and reduced to its field `u` by `solve` (`resolve_init`, solvers/strategy.jl); it is converted to the layout and element type of the cache. Rules and values are unchanged.
starting_point(init, c) = init
starting_point(U::AbstractMatrix, c) = Matrix{eltype(c)}(reshape(U, c.nu, c.ns))

default_init(f::Additive) = f.λ
default_init(::Additive{<:RegularizationTerm,SCurve}) = Heuristic()   # the level is that of the ℓq term, not of the Tikhonov solution
default_init(::Additive{<:RegularizationTerm,<:AbstractVector}) = LCurve()
default_init(::Multiplicative) = Heuristic()

"""
    setup(prob, prior, R)

Setup shared by all solvers: linear cache of the problem whitened by the noise covariance, and assembled regularization.

**Inputs**
- `prob` - `InverseProblem`: inverse problem
- `prior` - `RegularizationTerm`: regularization term of the formulation
- `R` - noise covariance (see [`solve`](@ref)), `nothing` if not provided

**Outputs**
- `c` - `DenseCache` or `BlockCache`: linear cache
- `reg` - `Regularization`: assembled regularization
"""
function setup(prob::InverseProblem, prior::RegularizationTerm, R)
    has_sample_operator(prior) && throw(ArgumentError("an operator on the columns (Lc) requires a space–frequency or space–time problem with a matrix of data; for a vectorized problem, use `L = space_sample_operator(…)` and `samples`"))
    c = linear_cache(prob, R)
    reg = Regularization(groups(prior, c.nu), c.nu)
    return c, reg
end

"""
    solve_joint(prob, f::Union{Additive,Multiplicative}, IR(); R = nothing, precision = false, tol = 1e-8, maxiter = 100, init, trace = false)

IR resolution of the additive and multiplicative formulations, the whole problem being solved at once (see [`solve`](@ref) for the keywords).

**Inputs**
- `prob` - `InverseProblem`: inverse problem
- `f` - `Additive` or `Multiplicative`: formulation
- keywords: see [`solve`](@ref)

**Outputs**
- `sol` - `InverseSolution`: solution, regularization parameter(s), noise and signal precisions (`hyper.τn`, `hyper.τs`), convergence information and, if requested, posterior precision
"""
function solve_joint(prob::InverseProblem, f::Union{Additive,Multiplicative}, ::IR; R = nothing, precision = false, tol = 1e-8, maxiter = 100, init = default_init(f), trace = false)
    c, reg = setup(prob, f.prior, R)
    return ir_solve(prob, f, c, reg, noise_spec(nothing, R), posterior_request(precision), tol, maxiter, starting_point(init, c), recorder(trace))
end

# Function barrier: the types of the cache (regime of the problem) and of the smoothing operator (identity, invertible or not) depend on the values of the data, the solver is compiled for the concrete types.
function ir_solve(prob, f, c, reg, τnspec, request, tol, maxiter, init, rec)
    sys = linear_system(c, reg.L)
    st = ir_fixed_point(f, sys, reg, init; tol, maxiter, rec)
    hyper = with_rule_status(fixed_point_hyperparameters(τnspec, c, reg, st.λ, st.U), selection_status(f, c, reg, st.U, st.W))
    Q, post = posterior_output(request, c, reg.L, st.D, hyper.τn)
    return InverseSolution(output_shape(prob, st.U), st.λ, hyper,
                           length(st.history), st.converged, st.history, Q, post, solver_weights(reg, st.W, st.λ), solver_trace(rec, reg))
end

# Rules that may have no solution: status in `hyper.rule_satisfied` (warning displayed by `solve`, solvers/strategy.jl)
selection_status(f::Formulation, c, reg, U, W) = nothing
selection_status(f::Additive, c, reg, U, W) = rule_satisfied(f.λ, c, reg, U, W)
with_rule_status(hyper, ::Nothing) = hyper
with_rule_status(hyper, status::Bool) = (; hyper..., rule_satisfied = status)

# Hyperparameters at the fixed point, λ being known
#
# Bayesian model of `utils/bayes.jl`: likelihood ∝ exp(-c τn ‖r‖²), prior of group g ∝ exp(-φ_g τs_g ‖v_g‖^q_g), with c = 1/2, φ = 1/q (real data) or c = φ = 1 (complex data). Its MAP is ‖r‖² + Σ_g λ_g ‖v_g‖^q_g with λ_g = φ_g τs_g / (c τn), the problem solved by the IR algorithm. In the Gaussian approximation at the fixed point, the prior has precision Lᴴ D_u L, D_u = diag(τu_g W_g), with λ_g = τu_g / τn, i.e. D_u = τn D (D = λ W of the last linear solve). The hyperparameters are the MAP of p(τn, τu | y), in (log τn, log τu) with p(τ) ∝ 1/τ (Gamma(a → 0, b → 0) hyperprior), i.e. the maximum of p(y | τn, τu); λ being known, y ~ N(0, (I + H (LᴴDL)⁻¹ Hᴴ) / τn) and the MAP reduces to a maximization over τn, written as the mode of the full conditional of the Bayesian model in which ‖r‖² is replaced by the quadratic form of the marginal (`noise_precision`):
#   τn = (a + ν) / (b + c yᴴ(I + H (LᴴDL)⁻¹ Hᴴ)⁻¹ y) ≈ N / yᴴ(y - H û)      (ν = N/2 real, N complex)
# (push-through identity, û solution of the last linear solve), and τs_g = c λ_g τn / φ_g (= q_g λ_g τn / 2 real, λ_g τn complex). τn is estimated when R is not provided, 1 (R is the exact noise covariance) when it is (`noise_spec`).
fixed_point_noise_precision(::Estimated, F, c, U) = noise_precision(F, ndata(c), marginal_quadratic(c, U))
fixed_point_noise_precision(τ::Real, F, c, U) = float(τ)

# Outer exponent of the norm of a term (‖v‖_q^q or ‖V‖_{p,q}^q)
norm_exponent(t::Union{Lq,Lpq}) = t.q

group_parameter(λ::Real, g) = λ
group_parameter(λ::AbstractVector, g) = λ[g]

function fixed_point_hyperparameters(τnspec, c, reg, λ, U)
    F = field(eltype(c))
    τn = fixed_point_noise_precision(τnspec, F, c, U)
    τs = [misfit_factor(F) * group_parameter(λ, g) * τn / prior_factor(F, norm_exponent(t)) for (g, t) in enumerate(reg.terms)]
    return (τn = τn, τs = τs)
end

# Initial solution (Tikhonov, or given by the user), then IR fixed point
function ir_fixed_point(f::Formulation, sys, reg, init; tol, maxiter, rec = NoTrace())
    U0 = initial_solution(sys, reg, init)[1]
    ε = dampings(reg, apply(reg.L, U0))
    return reweighting(sys, reg, f, U0, ε; tol, maxiter, rec)
end

# Additive regularization with quadratic terms only (Lq(2) everywhere): the IR weights are constant (W = 1), the problem is a (generalized, possibly multi-parameter) Tikhonov regularization and the initial solution is the final one — a single linear solve.
function ir_fixed_point(f::Additive, sys, reg, init; tol, maxiter, rec = NoTrace())
    is_quadratic(reg) || return invoke(ir_fixed_point, Tuple{Formulation,Any,Any,Any}, f, sys, reg, init; tol, maxiter, rec)
    c = sys.c
    T = real(eltype(c))
    W = ones(T, reg.nout, c.ns)
    λ = regularization_parameter(f, sys, reg, nothing, W, zeros(T, ngroups(reg)))
    D = scale_weights!(similar(W), W, λ, reg)
    U = weighted_solve!(Matrix{eltype(c)}(undef, c.nu, c.ns), sys, D)
    record!(rec, sys, reg, U, λ)
    return (; U, λ, W, D, converged = true, history = Float64[])
end

is_quadratic(reg::Regularization) = all(t -> t isa Lq && t.q == 2, reg.terms)
