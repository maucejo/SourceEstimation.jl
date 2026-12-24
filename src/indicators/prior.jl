# Prior distribution at the solution ---------------------------------------------------------------
#
# Numerical part of `priorplot`. Two densities describe the prior of a component v of L u (conventions of utils/bayes.jl):
#   - the generalized Gaussian law of its group, of parameters τs and q;
#   - its equivalent Gaussian law at the solution, N(0, 1/(τn Dᵢ)), used by the last linear solve.

"""
    PriorAnalysis

Result of [`prior_analysis`](@ref).

**Fields**
- `v` - `Vector`: components of `L u`
- `std` - `Vector{Float64}`: standard deviations of the equivalent Gaussian prior of each component, `1/√(τn Dᵢ)`
- `rows` - `Vector{Vector{Int}}`: components of each group
- `τs`, `q` - `Vector{Float64}`: signal precision and shape of the generalized Gaussian prior of each group (`NaN` for the `ARD` prior and for the mixed norms `Lpq`, which have no density common to the components of the group)
- `smoothed` - `Bool`: `true` if the prior has a smoothing operator, `false` if `L = I` (`v = u`)
"""
struct PriorAnalysis{T<:Number}
    v::Vector{T}
    std::Vector{Float64}
    rows::Vector{Vector{Int}}
    τs::Vector{Float64}
    q::Vector{Float64}
    smoothed::Bool
end

"""
    prior_analysis(sol; sample = nothing)

Prior distribution of the components `v` of `L u` at the solution: parameters of the generalized Gaussian law of each group, `p(v) ∝ exp(-φ τs |v|^q)` (`φ = 1/q` for real data, 1 for complex data), and standard deviations of the equivalent Gaussian law of each component, defined by the weights of the last iteration. For the additive and multiplicative formulations, the precisions are those of the equivalent Bayesian model (`sol.hyper`). See [`priorplot`](@ref).

A component with a small equivalent standard deviation is strongly attracted to zero; a sparse prior gives a large one to the few components that carry the source.

**Inputs**
- `sol` - `InverseSolution`: solution of any algorithm except [`Gibbs`](@ref)
- `sample` - `Nothing` or `Integer`: sample (column of `u`), required if there are several ones

**Outputs**
- `pa` - [`PriorAnalysis`](@ref)

**Example**
```julia
pa = prior_analysis(solve(prob, Bayesian(Lq(1.0))))
pa.std[argmax(abs.(pa.v))]     # prior standard deviation of the largest component
```
"""
function prior_analysis(sol::InverseSolution; sample = nothing)
    persample = sol.weights isa AbstractVector
    w = solution_weights(sol, persample ? sample : nothing)
    ns = size(w.W, 2)
    # independent samples: weights and hyperparameters of the sample; coupled samples: column of the weights
    u = persample ? sol.u[:, sample:sample] : reshape(sol.u, :, ns)
    j = persample || ns == 1 ? 1 : something(sample, 0)
    persample || ns > 1 || sample === nothing || throw(ArgumentError("the solution has a single set of components, omit `sample`"))
    j in 1:ns || throw(ArgumentError("the solution has $ns samples: choose one with `sample = j`, 1 ≤ j ≤ $ns"))
    τn = persample ? sol.hyper.τn[sample] : sol.hyper.τn
    laws = [group_law(t, sol.hyper, g, persample ? sample : 1) for (g, t) in enumerate(w.reg.terms)]
    return PriorAnalysis(apply(w.reg.L, u)[:, j], 1 ./ sqrt.(τn .* w.D[:, j]), w.reg.rows, first.(laws), last.(laws), !(w.reg.L isa IdentitySmoothing))
end

group_law(t, hyper, g, j) = (NaN, NaN)
group_law(t::Lq, hyper, g, j) = (Float64(hyper.τs[g, j]), Float64(haskey(hyper, :q) ? hyper.q[g, j] : t.q))

"""
    prior_density(F, r, τ, q)

Density at a component of modulus `r` of the generalized Gaussian prior of precision `τ` and shape `q` (`q = 2`: Gaussian law of standard deviation `1/√τ`), for real or complex (density in the complex plane) data.

**Inputs**
- `F` - `RealField` or `ComplexField`: field of the data
- `r` - `Real`: modulus
- `τ` - `Real`: precision
- `q` - `Real`: shape

**Outputs**
- `p` - `Float64`: density
"""
function prior_density(F::Field, r, τ, q)
    k, a = prior_dimension(F), prior_factor(F, q) * τ
    # sphere of radius r: 2 points (real), circle of length 2πr (complex)
    return exp(log(q) + k / q * log(a) - log(k == 1 ? 2 : 2π) - loggamma(k / q) - a * r^q)
end
