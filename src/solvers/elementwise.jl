# Element-wise Bayesian algorithm (Relevance Vector Regression) ----------------------------
#
# Hierarchical model with one Gaussian prior precision per component of v = L u:
#     p(v_i | τ_i) ∝ exp(-φ τ_i |v_i|²),   τ_i ~ Gamma(a_i, b), a_i = 1 (`HYPER_A_ARD`)   (φ = 1/2 real, 1 complex)
# The MAP alternates the closed-form updates
#     τ_i = (a_i + k/2 - 1) / (b + φ |v_i|²),   τn (if estimated),
#     u   = (Hᴴ H + Lᴴ Λ L)⁻¹ Hᴴ y,   Λ = φ τ / (c τn) = τ / τn
# (normal equations or Woodbury identity, see `linsolve.jl`).


# Initial weights D (size of L U): one value, or one value per sample (column)
initial_weights(c::Union{DenseCache,SparseCache}, reg, λ::Real) = fill(float(λ), reg.nout, c.ns)
initial_weights(c::BlockCache, reg, λ::AbstractVector) = repeat(transpose(float.(λ)), reg.nout, 1)
initial_weights(c::BlockCache, reg, λ::Real) = fill(float(λ), reg.nout, c.ns)

"""
    solve_joint(prob, f::Bayesian{<:ARDPrior}, ElementWise(); R = nothing, precision = false, tol = 1e-8, maxiter = 200, init = nothing, trace = false)

Element-wise Bayesian regularization (Relevance Vector Regression): MAP of the hierarchical model of an [`ARD`](@ref) prior, where each component of `L u` has its own Gaussian prior precision `τ_i`, alternating the updates of the precisions, of `τn` (if `Estimated()`) and of `u`.

**Inputs**
- `prob` - `InverseProblem`: inverse problem
- `f` - `Bayesian`: Bayesian formulation with an `ARD` prior (`τn` fixed or estimated, as for `MAP()`)
- `R` - noise covariance (see [`solve`](@ref)), `nothing` if not provided
- `precision` - `Bool`: also return the posterior precision `τn (H̃ᴴH̃ + Lᴴ Λ L)` and the posterior
  model (see [`solve`](@ref))
  (`H̃ = R^{-1/2} H`)
- `tol` - `Real`: tolerance on the relative `ℓ1` variation of `u`
- `maxiter` - `Integer`: maximum number of iterations
- `init` - `Nothing`, `Real`, `ParameterChoice` or `AbstractMatrix`: initial Tikhonov parameter — by default `‖2 Hᴴ y‖∞` (per sample for a block-diagonal operator) —, or initial field `u` (the `InverseSolution` given to [`solve`](@ref))

**Outputs**
- `sol` - `InverseSolution`: MAP estimate, element-wise regularization parameters `Λ = τ / τn` (layout of `L u`; MAP `½‖y - Hu‖²_R + ½ Σᵢ Λᵢ |vᵢ|²` for real data, `‖y - Hu‖²_R + Σᵢ Λᵢ |vᵢ|²` for complex data) in `sol.λ`, hyperparameters `(τn, τs)` in `sol.hyper` (`τs`: element-wise precisions), convergence information and, if requested, posterior precision
"""
function solve_joint(prob::InverseProblem, f::Bayesian{<:ARDPrior}, ::ElementWise; R = nothing, precision = false, tol = 1e-8, maxiter = 200, init = nothing, trace = false)
    c, reg = setup(prob, f.prior, R)
    s = normalization(c, f.τs)
    return elementwise_solve(prob, normalize_cache(c, s), c, s, reg, noise_spec(f.τn, R),
                             posterior_request(precision), tol, maxiter, elementwise_init(starting_point(init, c), s), recorder(trace))
end

# Function barrier (see `ir_solve`); `c`: cache of the normalized problem, `c0`: cache of the original one, `s`: scales
function elementwise_solve(prob, c, c0, s, reg, τnspec0, request, tol, maxiter, init, rec)
    τnspec = normalized_noise(τnspec0, s)
    F = field(eltype(c))
    N = ndata(c)

    sys = linear_system(c, reg.L)
    U = elementwise_start(init, sys, reg)
    Unew = similar(U)
    Vbuf = smoothing_buffer(reg.L, U)
    τs = zeros(real(eltype(c)), reg.nout, c.ns)
    D = similar(τs)
    τn = 1.0

    history = sizehint!(Float64[], maxiter)
    converged = false
    for _ in 1:maxiter
        elementwise_precision!(τs, F, apply!(Vbuf, reg.L, U))
        τn = update_noise_precision(τnspec, F, N, residual_norm2!(sys, U))
        D .= prior_factor(F, 2.0) .* τs ./ (misfit_factor(F) * τn)
        weighted_solve!(Unew, sys, D)
        crit = relative_change(Unew, U)
        push!(history, crit)
        U, Unew = Unew, U
        record!(rec, sys, reg, U, D, τn, τs)
        if crit < tol
            converged = true
            break
        end
    end
    # back to the units of the problem
    τn, τs, D = physical_noise(τnspec0, τn, s), physical_signal(τs, 2, s), physical_weights(D, s)
    Q, post = posterior_output(request, c0, reg.L, D, τn)
    hyper = (τn = τn, τs = τs)
    return InverseSolution(output_shape(prob, physical_unknown(U, s)), D, hyper, length(history), converged, history, Q, post, solver_weights(reg, D, 1.0), solver_trace(rec, reg, s))
end

# Starting point in normalized units: parameter of the Tikhonov solution, or field given by the user
elementwise_init(init, s) = normalized_parameter(init, s)
elementwise_init(U::AbstractMatrix, s) = normalized_unknown(U, s)

elementwise_start(U::AbstractMatrix, sys, reg) = U
elementwise_start(init, sys, reg) =
    weighted_solve!(Matrix{eltype(sys.c)}(undef, sys.c.nu, sys.c.ns), sys, initial_weights(sys.c, reg, initial_lambda(init, sys.c, reg)))

# Initial Tikhonov parameter: ‖2 Hᴴ y‖∞ by default, a fixed value, or a parameter choice rule
initial_lambda(::Nothing, c, reg) = lambda_max(c)
initial_lambda(λ::Real, c, reg) = float(λ)
initial_lambda(rule::ParameterChoice, c, reg) =
    select_parameter(rule, c, reg.L, ones(real(eltype(c)), reg.nout, c.ns))
