# Analysis of the regularization parameter ------------------------------------------------------
#
# Numerical part of the diagnostic plots (`lcurveplot`, `criterionplot`, `filterplot`), without any dependence on Makie. Everything is computed from the spectral data of the weighted problem min ‖y - Hu‖² + λ ‖W^{1/2} L u‖² (utils/spectrum.jl): the results do not depend on the nature of the unknown (real or complex, space, time or frequency).

"""
    RuleAnalysis

Criterion of a parameter choice rule as a function of `λ` (field `rules` of a [`ParameterAnalysis`](@ref)).

**Fields**
- `rule` - `ParameterChoice`: rule
- `name` - `String`: name of the rule and of its options
- `quantity` - `String`: quantity represented by `values`
- `values` - `Vector{Float64}`: criterion on the grid of the analysis
- `target` - `Nothing` or `Float64`: level to be reached (`Discrepancy`, `SCurve`)
- `λ` - `Float64`: selected parameter
- `found` - `Bool`: does the rule have a solution?
- `bound` - `Bool`: is the selected parameter a bound of the search interval of [`solve`](@ref), between the squares of the extreme (generalized) singular values? The optimum of the criterion may then lie outside the interval
- `misfit`, `seminorm` - `Float64`: `‖y - Hu‖²` and `‖W^{1/2} L u‖²` for the selected parameter
"""
struct RuleAnalysis
    rule::ParameterChoice
    name::String
    quantity::String
    values::Vector{Float64}
    target::Union{Nothing,Float64}
    λ::Float64
    found::Bool
    bound::Bool
    misfit::Float64
    seminorm::Float64
end

"""
    ParameterAnalysis

Result of [`parameter_analysis`](@ref).

**Fields**
- `λ` - `Vector{Float64}`: grid of regularization parameters, in increasing order
- `misfit` - `Vector{Float64}`: `‖y - Hu‖²_{R⁻¹}` on the grid
- `seminorm` - `Vector{Float64}`: `‖W^{1/2} L u‖²` on the grid
- `rules` - `Vector{RuleAnalysis}`: criterion and selected parameter of each rule
- `solution` - `Nothing` or `NamedTuple`: `λ`, `misfit` and `seminorm` of the solution given to the analysis
"""
struct ParameterAnalysis
    λ::Vector{Float64}
    misfit::Vector{Float64}
    seminorm::Vector{Float64}
    rules::Vector{RuleAnalysis}
    solution::Union{Nothing,@NamedTuple{λ::Float64, misfit::Float64, seminorm::Float64}}
end

"""
    parameter_analysis(prob; rules = (LCurve(), GCV(), BayesEstimator()), prior = Lq(2.0), R = nothing, sample = nothing, npoints = 200, λrange = nothing)
    parameter_analysis(prob, sol; rules, R = nothing, sample = nothing, npoints = 200, λrange = nothing)

Residual, solution norm and criteria of the parameter choice rules as functions of the regularization parameter `λ`, and parameters selected by the rules. See [`lcurveplot`](@ref) and [`criterionplot`](@ref).

Without solution, the analysis is that of the (generalized) Tikhonov regularization `‖y - Hu‖² + λ ‖Lu‖²`, `L` being the operator of `prior`. For the other terms, the criteria depend on the weights of the iteratively reweighted algorithm: given a solution, the analysis is that of the weighted problem of the last iteration. If the solution has several parameters (one per group, `ARD` prior), `λ` is a factor common to all of them, equal to 1 for the solution.

**Inputs**
- `prob` - `InverseProblem`: inverse problem (dense or block-diagonal operator)
- `sol` - `InverseSolution`: solution of the problem (except with [`Gibbs`](@ref))
- `rules` - `Tuple` or `Vector` of `ParameterChoice`, or a single rule (`Heuristic` and `LambdaMax` have no criterion)
- `prior` - `RegularizationTerm`: term whose operator `L` is used without solution
- `R` - noise covariance, the same as in [`solve`](@ref); required by `Discrepancy` and `UPRE`
- `sample` - `Nothing` or `Integer`: sample (frequency) of a block-diagonal problem — required if the solution was computed frequency by frequency; by default, a parameter common to all the samples
- `npoints` - `Integer`: number of points of the grid
- `λrange` - `Nothing` or `Tuple`: bounds of the grid, by default from two decades below the square of the smallest nonzero (generalized) singular value to that of the largest one, extended to one decade around the selected parameters

**Outputs**
- `pa` - [`ParameterAnalysis`](@ref)

**Example**
```julia
pa = parameter_analysis(prob; rules = (LCurve(), Discrepancy()), R = σ² * I)
[(r.name, r.λ) for r in pa.rules]
sol = solve(prob, Additive(Lq(1.0); λ = GCV()))
pa = parameter_analysis(prob, sol; rules = GCV())     # criterion at the last iteration
```
"""
function parameter_analysis(prob::InverseProblem; prior::RegularizationTerm = Lq(2.0), R = nothing, sample = nothing, kwargs...)
    p, Rp = sample_problem(prob, R, sample)
    c, reg = setup(p, prior, Rp)
    W = ones(real(eltype(c)), reg.nout, c.ns)
    return analyze_parameter(c, reg, nothing, W, nothing, R; kwargs...)
end

function parameter_analysis(prob::InverseProblem, sol::InverseSolution; R = nothing, sample = nothing, kwargs...)
    w = solution_weights(sol, sample)
    p, Rp = sample_problem(prob, R, sol.weights isa AbstractVector ? sample : nothing)
    c = linear_cache(p, Rp)
    check_weights(w, c)
    W, λ = common_weights(w)
    U = sol.weights isa AbstractVector ? sol.u[:, sample:sample] : reshape(sol.u, c.nu, c.ns)
    return analyze_parameter(c, w.reg, U, W, λ, R; kwargs...)
end

# Sub-problem of a sample of a block-diagonal problem, with its noise covariance
sample_problem(prob, R, ::Nothing) = (prob, R)
function sample_problem(prob::InverseProblem{<:BlockDiagonalOperator}, R, j::Integer)
    j in axes(prob.y, 2) || throw(ArgumentError("sample = $j, but the problem has $(size(prob.y, 2)) samples"))
    return InverseProblem(prob.H.blocks[j], prob.y[:, j]), sample_noise(noise_model(R, prob.y), j, size(prob.y, 1))
end
sample_problem(prob, R, j) = throw(ArgumentError("`sample` selects a sample of a block-diagonal problem: this problem is solved as a whole"))

# Weights of a solution, or of one of its samples
solution_weights(sol::InverseSolution, sample) = select_weights(sol.weights, sample)
select_weights(::Nothing, sample) = throw(ArgumentError("the solution has no weights: they are those of the last iteration of an iterative algorithm (not defined for `Gibbs`)"))
select_weights(w::SolverWeights, ::Nothing) = w
select_weights(w::SolverWeights, sample) = throw(ArgumentError("the problem was solved as a whole: there is a single set of weights, omit `sample`"))
select_weights(w::AbstractVector, ::Nothing) =
    throw(ArgumentError("one set of weights per sample (frequency-by-frequency resolution): choose one with `sample = j`, 1 ≤ j ≤ $(length(w))"))
select_weights(w::AbstractVector, j::Integer) =
    j in eachindex(w) ? w[j] : throw(ArgumentError("sample = $j, but the solution has $(length(w)) samples"))

function check_weights(w, c)
    size(w.W) == (w.reg.nout, c.ns) ||
        throw(ArgumentError("the weights of the solution do not match the problem (problems with an operator along the samples are assembled, their SVD is not available)"))
    all(isfinite, w.D) ||
        throw(ArgumentError("infinite weights at the last iteration: the term of a group vanishes (`L u = 0`) and its regularization parameter diverges (see `sol.λ`), the weighted problem has no spectral analysis"))
    return nothing
end

# D = λ W with a common λ, or D itself (factor 1) with several parameters
common_weights(w::SolverWeights) = allequal(w.λ) ? (w.W, first(w.λ)) : (w.D, 1.0)

function analyze_parameter(c, reg, U, W, λsol, R; rules = (LCurve(), GCV(), BayesEstimator()), npoints::Integer = 200, λrange = nothing)
    s, m = spectrum(c, reg.L, W), ndata(c)
    isempty(s.γ) && throw(ArgumentError("no regularized component: the parameter cannot be analyzed"))
    rs = rules isa ParameterChoice ? (rules,) : rules
    foreach(r -> check_analysis_rule(r, R), rs)
    spectral = [spectral_rule(r, reg, U, W) for r in rs]
    selected = [selected_parameter(r, s, m) for r in spectral]
    if λrange === nothing
        # singular values above the rounding errors, and two decades below the smallest one: vertical part of the L-curve
        γmax = maximum(s.γ)
        γmin = minimum(γ for γ in s.γ if γ > max(m, length(s.γ)) * eps(Float64) * γmax)
        lo, hi = 1e-2 * γmin^2, γmax^2
        kept = [λ for (λ, found) in selected if found]
        λsol === nothing || push!(kept, λsol)
        lo, hi = min(lo, minimum(kept; init = Inf) / 10), max(hi, 10 * maximum(kept; init = 0.0))     # one decade around the selected parameters
    else
        lo, hi = λrange
        0 < lo < hi || throw(ArgumentError("λrange must be an increasing pair of positive numbers"))
    end
    search = extrema(lambda_grid(s.γ))
    grid = exp10.(range(log10(lo), log10(hi); length = npoints))
    analyses = map(rs, spectral, selected) do rule, sr, (λ, found)
        quantity, values, target = rule_curve(rule, sr, s, m, grid)
        RuleAnalysis(rule, rule_name(rule), quantity, values, target, λ, found, found && target === nothing && any(b -> isapprox(λ, b; rtol = 1e-3), search), misfit(s, λ), seminorm(s, λ))
    end
    solution = λsol === nothing ? nothing : (λ = Float64(λsol), misfit = Float64(misfit(s, λsol)), seminorm = Float64(seminorm(s, λsol)))
    return ParameterAnalysis(grid, [misfit(s, λ) for λ in grid], [seminorm(s, λ) for λ in grid], collect(RuleAnalysis, analyses), solution)
end

check_analysis_rule(rule, R) = check_rule(rule, R)
check_analysis_rule(rule::Union{Heuristic,LambdaMax}, R) = throw(ArgumentError("$rule is an initialization rule, without criterion"))

selected_parameter(rule::Union{InteriorRule,TargetRule}, s, m) = find_parameter(rule, s, m)
selected_parameter(rule, s, m) = (select_parameter(rule, s, m), true)

# Quantity, values on the grid (with their natural sign) and target
function rule_curve(rule, sr, s, m, grid)
    J = criterion(rule, s, m)
    σ = maximized(rule) ? -1 : 1
    return criterion_name(rule), Float64[σ * J(log10(λ)) for λ in grid], nothing
end
rule_curve(rule::Discrepancy, sr, s, m, grid) =
    "‖y - Hu‖²", Float64[misfit(s, λ) for λ in grid], rule.τ^2 * m * rule.σ2
function rule_curve(rule::SCurve, sr, s, m, grid)
    a = rule.level / sr.ξ                                   # ‖W^{1/2} L u‖² → R(L u)
    return "R(Lu)", Float64[a * seminorm(s, λ) for λ in grid], rule.level
end

maximized(::ParameterChoice) = false
maximized(::LCurve) = true
maximized(::BayesianLCurve{<:Union{MaximumCurvature,MaximumAngularSpeed}}) = true

criterion_name(::LCurve) = "Curvature"
criterion_name(::GCV) = "GCV functional"
criterion_name(::BayesEstimator) = "J_MAP"
criterion_name(::UPRE) = "Predictive risk"
criterion_name(::UCurve) = "U"
criterion_name(::Reginska) = "log ρ + μ log ξ"
criterion_name(::BayesianLCurve{MarginalMAP}) = "J₁ = ζ + η"
criterion_name(::BayesianLCurve{MaximumCurvature}) = "Curvature"
criterion_name(::BayesianLCurve{MinimumSpeed}) = "J₂ (squared speed)"
criterion_name(::BayesianLCurve{MaximumAngularSpeed}) = "J₃ (angular speed)"

rule_name(rule::ParameterChoice) = string(nameof(typeof(rule)))
rule_name(rule::Discrepancy) = rule.τ == 1 ? "Discrepancy" : "Discrepancy (τ = $(rule.τ))"
rule_name(rule::Reginska) = rule.μ == 1 ? "Reginska" : "Reginska (μ = $(rule.μ))"
rule_name(rule::SCurve) = "SCurve ($(rule.level))"
function rule_name(rule::BayesianLCurve)
    options = String[]
    rule.criterion isa MarginalMAP || push!(options, string(nameof(typeof(rule.criterion))))
    rule.prior == GammaPrior() || push!(options, string(nameof(typeof(rule.prior))))
    return isempty(options) ? "BayesianLCurve" : "BayesianLCurve ($(join(options, ", ")))"
end

# Filter factors ----------------------------------------------------------------------------------

"""
    FilterAnalysis

Result of [`filter_analysis`](@ref).

**Fields**
- `γ` - `Vector{Float64}`: generalized singular values of `(H, D^{1/2} L)`, in decreasing order
- `factors` - `Vector{Float64}`: filter factors `fᵢ = γᵢ² / (γᵢ² + 1)`, between 0 (component filtered out) and 1 (component kept)
- `nfree` - `Int`: number of components left unregularized (null space of `L`, filter factor 1)
- `effective` - `Float64`: effective number of parameters `nfree + Σᵢ fᵢ`, the trace of the influence matrix `y ↦ H u`
- `ndata`, `nunknowns` - `Int`: numbers of data and of unknowns
"""
struct FilterAnalysis
    γ::Vector{Float64}
    factors::Vector{Float64}
    nfree::Int
    effective::Float64
    ndata::Int
    nunknowns::Int
end

"""
    filter_analysis(prob, sol; R = nothing, sample = nothing)

Filter factors of a solution: part of each (generalized) singular component of the data kept by the regularization. The solution of any algorithm except [`Gibbs`](@ref) is that of the weighted problem `min ‖y - Hu‖² + ‖D^{1/2} L u‖²`, `D` being the scaled weights of the last iteration: the filter factors are defined for all the formulations and priors. For non-quadratic terms, they depend on the solution, i.e. on the data. See [`filterplot`](@ref).

**Inputs**
- `prob` - `InverseProblem`: inverse problem (dense or block-diagonal operator)
- `sol` - `InverseSolution`: solution of the problem (except with [`Gibbs`](@ref))
- `R` - noise covariance, the same as in [`solve`](@ref)
- `sample` - `Nothing` or `Integer`: sample (frequency) of a solution computed frequency by frequency

**Outputs**
- `fa` - [`FilterAnalysis`](@ref)

**Example**
```julia
sol = solve(prob, Multiplicative(Lq(1.0)))
filter_analysis(prob, sol).effective     # effective number of parameters
```
"""
function filter_analysis(prob::InverseProblem, sol::InverseSolution; R = nothing, sample = nothing)
    w = solution_weights(sol, sample)
    c = linear_cache(sample_problem(prob, R, sample)...)
    check_weights(w, c)
    s = spectrum(c, w.reg.L, w.D)
    γ = sort(Vector{Float64}(s.γ); rev = true)
    f = filter_factors(γ, 1.0)
    return FilterAnalysis(γ, f, s.nfree, s.nfree + sum(f), ndata(c), c.nu * c.ns)
end
