# Visualization ---------------------------------------------------------------------------------
#
# Plotting functions are declared here and implemented in the package extension
# `SourceEstimationMakieExt` (ext/), loaded automatically with Makie or one of its backends
# (CairoMakie, GLMakie, WGLMakie).

"""
    picardplot(ip::IllPosedness; components = :rank, smoothed = true, figure = (;), axis = (;), legend = true)
    picardplot(prob::InverseProblem; R = nothing, window = 5, τ = 2, sample = nothing, kwargs...)
    picardplot(H, y; R = nothing, kwargs...)

Picard plot of an inverse problem: singular values `σᵢ` of the (whitened) operator, Fourier coefficients of the data `βᵢ = |vᵢᴴ y|` and ratio `β̄ᵢ / σᵢ` of the smoothed coefficients to the singular values (field `βm` of the analysis), against the index `i` (integer ticks), on a logarithmic scale, with the noise level `η` (dashed line) and the Picard index (dotted line). See [`ill_posedness`](@ref) for the computation of these quantities.

The discrete Picard condition holds when, above the noise level, the coefficients `βᵢ` decay faster than the singular values, i.e. when the ratio `β̄ᵢ / σᵢ` decreases; the components beyond the Picard index are dominated by the noise. The title summarizes the analysis: Picard index, Picard slope and condition number.

Requires Makie: load a backend first, e.g. `using CairoMakie`.

**Inputs**
- `ip` - `IllPosedness`: result of [`ill_posedness`](@ref)
- `prob` - `InverseProblem`, or `H`, `y`: problem to analyze, with the keywords `R`, `window` and `τ` of [`ill_posedness`](@ref); `sample` selects the frequency of a block-diagonal space–frequency problem (one analysis per sample)
- `components` - `:rank` (components up to the numerical rank, default), `:all`, or an `Integer`: number of components displayed
- `smoothed` - `Bool`: ratio computed with the smoothed coefficients `β̄ᵢ` (default) or the raw ones `βᵢ`
- `figure`, `axis` - `NamedTuple`: attributes of the `Figure` and of the `Axis`
- `legend` - `Bool`: legend below the axis

**Outputs**
- `fig` - `Makie.Figure`

**Example**
```julia
using CairoMakie
ip = ill_posedness(prob; R = σ² * I)
picardplot(ip)
```
"""
function picardplot end

"""
    picardplot!(ax, ip::IllPosedness; components = :rank, smoothed = true, noise = true, index = true,
                noisecolor = :gray50, indexcolor = :gray50)

Draw the Picard plot of `ip` (see [`picardplot`](@ref)) in an existing Makie `Axis`; its `y` scale is set to `log10` if it is not already logarithmic. The curves carry labels, so that `axislegend(ax)` or `Legend(fig[...], ax)` builds the legend.

**Inputs**
- `ax` - `Makie.Axis`: target axis
- `ip` - `IllPosedness`: result of [`ill_posedness`](@ref)
- `components`, `smoothed` - see [`picardplot`](@ref)
- `noise` - `Bool`: draw the noise level `η`
- `index` - `Bool`: draw the Picard index
- `noisecolor`, `indexcolor`: colors of these two lines

**Outputs**
- `ax` - `Makie.Axis`

**Example**
```julia
using CairoMakie
fig = Figure()
ax = Axis(fig[1, 1], yscale = log10, title = "Picard plot")
picardplot!(ax, ill_posedness(prob; R = σ² * I))
fig
```
"""
function picardplot! end

"""
    lcurveplot(pa::ParameterAnalysis; solution = true, figure = (;), axis = (;), legend = true)
    lcurveplot(prob[, sol]; rules, prior, R, sample, npoints, λrange, kwargs...)

L-curve of an inverse problem: solution norm `‖W^{1/2} L u‖²` against the residual `‖y - Hu‖²` for all the values of the regularization parameter, on logarithmic scales, with one marker per parameter choice rule and a circle on the solution given. The rules without solution are listed in the subtitle. See [`parameter_analysis`](@ref) for the computation, and for the meaning of the curve with and without solution.

A rule placing its marker on the vertical part of the curve under-regularizes (the residual no longer decreases, the solution norm explodes), on the horizontal part it over-regularizes.

Requires Makie: load a backend first, e.g. `using CairoMakie`.

**Inputs**
- `pa` - [`ParameterAnalysis`](@ref): result of [`parameter_analysis`](@ref)
- `prob`, `sol` - `InverseProblem` and, possibly, `InverseSolution`: problem to analyze, with the keywords `rules`, `prior`, `R`, `sample`, `npoints` and `λrange` of [`parameter_analysis`](@ref)
- `solution` - `Bool`: circle on the solution of the analysis
- `figure`, `axis` - `NamedTuple`: attributes of the `Figure` and of the `Axis`
- `legend` - `Bool`: legend with the selected parameters

**Outputs**
- `fig` - `Makie.Figure`

**Example**
```julia
using CairoMakie
lcurveplot(prob; rules = (LCurve(), GCV(), Discrepancy()), R = σ² * I)     # Tikhonov regularization
sol = solve(prob, Additive(Lq(1.0); λ = GCV()))
lcurveplot(prob, sol)                                                      # weighted problem of the last iteration
```
"""
function lcurveplot end

"""
    lcurveplot!(ax, pa::ParameterAnalysis; solution = true)
    lcurveplot!(ax, prob[, sol]; rules, prior, R, sample, npoints, λrange, solution = true)

Draw the L-curve (see [`lcurveplot`](@ref)) in an existing Makie `Axis`; its scales are set to `log10`. The curve and the markers carry labels, for `axislegend(ax)` or `Legend(fig[...], ax)`.

**Inputs**
- `ax` - `Makie.Axis`: target axis
- `pa`, or `prob` and `sol`, `solution` - see [`lcurveplot`](@ref)

**Outputs**
- `ax` - `Makie.Axis`

**Example**
```julia
using CairoMakie
fig = Figure()
lcurveplot!(Axis(fig[1, 1]), prob; rules = GCV())
fig
```
"""
function lcurveplot! end

"""
    criterionplot(pa::ParameterAnalysis; figure = (;), axis = (;), legend = true)
    criterionplot(prob[, sol]; rules, prior, R, sample, npoints, λrange, kwargs...)

Criterion of the parameter choice rules as a function of `λ`, one panel per rule: curve of the criterion with its natural sign (a curvature is maximized), selected parameter (dashed vertical line), level to be reached for `Discrepancy` and `SCurve` (dashed horizontal line) and parameter of the solution given (dotted vertical line). The subtitle gives the selected parameter, tells that it is a bound of the search interval of [`solve`](@ref) (the optimum may lie outside), or that the rule has no solution. The vertical scale is logarithmic for the positive criteria covering more than two decades.

The shape of the curve tells how reliable the choice is: a sharp optimum determines `λ`, a flat one leaves it undetermined over several decades, and a monotone criterion has no solution. See [`parameter_analysis`](@ref).

Requires Makie: load a backend first, e.g. `using CairoMakie`.

**Inputs**
- `pa` - [`ParameterAnalysis`](@ref), or `prob` and `sol` with the keywords of [`parameter_analysis`](@ref) (see [`lcurveplot`](@ref))
- `figure`, `axis` - `NamedTuple`: attributes of the `Figure` and of all the `Axis`
- `legend` - `Bool`: legend below the panels

**Outputs**
- `fig` - `Makie.Figure`

**Example**
```julia
using CairoMakie
criterionplot(prob; rules = (GCV(), LCurve(), UPRE(), Discrepancy()), R = σ² * I)
```
"""
function criterionplot end

"""
    filterplot(fa::FilterAnalysis; effective = true, label = "Filter factors", color = nothing, figure = (;), axis = (;), legend = true)
    filterplot(prob, sol; R = nothing, sample = nothing, kwargs...)

Filter factors of a solution against the index of the (generalized) singular components: 1 for a component of the data kept by the regularization, 0 for a component filtered out. The dotted line is their sum, the effective number of parameters of the solution. See [`filter_analysis`](@ref).

Requires Makie: load a backend first, e.g. `using CairoMakie`.

**Inputs**
- `fa` - [`FilterAnalysis`](@ref): result of [`filter_analysis`](@ref)
- `prob`, `sol` - `InverseProblem` and `InverseSolution`, with the keywords `R` and `sample` of [`filter_analysis`](@ref)
- `effective` - `Bool`: draw the effective number of parameters
- `label` - `String`: label of the curve
- `color`: color of the curve, by default the next one of the palette
- `figure`, `axis` - `NamedTuple`: attributes of the `Figure` and of the `Axis`
- `legend` - `Bool`: legend below the axis

**Outputs**
- `fig` - `Makie.Figure`

**Example**
```julia
using CairoMakie
sol = solve(prob, Multiplicative(Lq(1.0)))
filterplot(prob, sol)
```
"""
function filterplot end

"""
    filterplot!(ax, fa::FilterAnalysis; effective = true, label = "Filter factors", color = nothing)
    filterplot!(ax, prob, sol; R = nothing, sample = nothing, kwargs...)

Draw the filter factors of a solution (see [`filterplot`](@ref)) in an existing Makie `Axis`. Successive calls in the same axis use the successive colors of the palette, to compare solutions.

**Inputs**
- `ax` - `Makie.Axis`: target axis
- `fa`, or `prob` and `sol`, `effective`, `label`, `color` - see [`filterplot`](@ref)

**Outputs**
- `ax` - `Makie.Axis`

**Example**
```julia
using CairoMakie
fig = Figure()
ax = Axis(fig[1, 1], xlabel = "Component i", ylabel = "Filter factor")
filterplot!(ax, prob, sol_tikhonov; label = "Tikhonov")
filterplot!(ax, prob, sol_l1; label = "ℓ1")
axislegend(ax)
fig
```
"""
function filterplot! end

"""
    convergenceplot(sol; sample = nothing, groups = nothing, figure = (;), axis = (;), legend = true)

Convergence of an iterative algorithm: stopping criterion (relative variation of `u`) at each iteration and, if the solution was obtained with `trace = true`, residual, regularization terms, regularization parameters and, for the Bayesian formulation, precisions `τn` (when it is estimated) and `τs` and shape parameters `q`, one curve per group. The element-wise parameters of an `ARD` prior are represented by their minimum, median and maximum, and so are the parameters of more than 5 groups, unless `groups` selects some of them. See [`SolverTrace`](@ref).

For a problem solved frequency by frequency, the stopping criteria of all the samples are displayed, or all the panels for the one selected by `sample`.

Requires Makie: load a backend first, e.g. `using CairoMakie`.

**Inputs**
- `sol` - `InverseSolution`: solution of an iterative algorithm (see [`chainplot`](@ref) for the [`Gibbs`](@ref) sampler)
- `sample` - `Nothing` or `Integer`: sample of a problem solved frequency by frequency
- `groups` - `Nothing`, `Integer` or vector of `Integer`: groups displayed (one curve each); without effect on the element-wise parameters of an `ARD` prior
- `figure`, `axis` - `NamedTuple`: attributes of the `Figure` and of all the `Axis`
- `legend` - `Bool`: legend of the groups below the panels

**Outputs**
- `fig` - `Makie.Figure`

**Example**
```julia
using CairoMakie
sol = solve(prob, Bayesian(Lq(1.0)); trace = true)
convergenceplot(sol)
```
"""
function convergenceplot end

"""
    chainplot(sol; sample = nothing, parameters = (:τn, :τs, :q), groups = nothing, figure = (;), axis = (;), legend = true)

Markov chains of the hyperparameters sampled by the [`Gibbs`](@ref) algorithm: draws of each chain (left) and corresponding marginal densities (right), one row per hyperparameter. The titles give the convergence diagnostics, rank-normalized split R̂ (`R-hat`) and bulk effective sample size (`ESS`), those of `sol.hyper`. The fixed hyperparameters are not displayed, and the precisions `τs` are in decimal logarithm for an `ARD` prior, or when their draws cover more than three decades.

Well-mixed chains are superimposed and have the same density (R̂ < 1.01); separated chains, or chains drifting slowly, have not reached the posterior distribution.

Requires Makie: load a backend first, e.g. `using CairoMakie`.

**Inputs**
- `sol` - `InverseSolution`: solution obtained with [`Gibbs`](@ref)
- `sample` - `Nothing` or `Integer`: sample of a problem solved frequency by frequency (required in this case)
- `parameters` - `Symbol` or tuple of `Symbol`: hyperparameters displayed, among `:τn`, `:τs` and `:q`
- `groups` - `Nothing`, `Integer` or vector of `Integer`: groups displayed, by default all of them up to 4 groups, and the 4 ones of largest R̂ (the least converged) beyond. For an `ARD` prior: components of `L u`, by default the 3 ones of smallest precision (the most active). A note above the panels tells when a part of the groups or components is displayed
- `figure`, `axis` - `NamedTuple`: attributes of the `Figure` and of the `Axis` of the chains
- `legend` - `Bool`: legend of the chains

**Outputs**
- `fig` - `Makie.Figure`

**Example**
```julia
using CairoMakie
sol = solve(prob, Bayesian(Lq(1.0)), Gibbs())
chainplot(sol)
chainplot(sol; parameters = :q)
```
"""
function chainplot end

"""
    priorplot(sol; sample = nothing, groups = nothing, points = nothing, quantity = nothing, figure = (;), axis = (;), legend = true)
    priorplot(pa::PriorAnalysis; kwargs...)

Prior distribution of the components `v` of `L u` at the solution, one row per group (see [`prior_analysis`](@ref)):

* left: density of the generalized Gaussian prior of the group (parameters `τs` and `q` in the title), and equivalent Gaussian densities of some components, defined by the weights of the last iteration. The dotted lines are the moduli of these components in the solution. The densities (in the complex plane for complex data) are functions of the modulus, on logarithmic scales, where a Gaussian law is a plateau that falls beyond its standard deviation;
* right: standard deviation of the equivalent Gaussian prior of all the components, and modulus of the components.

An `ARD` prior and a mixed norm `Lpq` have no density common to the components of a group: only the equivalent Gaussian laws are displayed.

Requires Makie: load a backend first, e.g. `using CairoMakie`.

**Inputs**
- `sol` - `InverseSolution`: solution of any algorithm except [`Gibbs`](@ref), or `pa`, result of [`prior_analysis`](@ref)
- `sample` - `Nothing` or `Integer`: sample displayed, required if there are several ones
- `groups` - `Nothing`, `Integer` or vector of `Integer`: groups displayed, by default all of them up to 4 groups, and the 4 ones containing the largest components beyond
- `points` - `Nothing`, `Integer` or vector of `Integer`: components of `L u` whose equivalent Gaussian density is drawn, by default the largest one of each group and the median one
- `quantity` - `String`: name of the components in the labels, by default `"u"` without smoothing operator (`L = I`) and `"Lu"` otherwise
- `figure`, `axis` - `NamedTuple`: attributes of the `Figure` and of the `Axis` of the densities
- `legend` - `Bool`: legends

**Outputs**
- `fig` - `Makie.Figure`

**Example**
```julia
using CairoMakie
sol = solve(prob, Bayesian(Lq(1.0)))
priorplot(sol)
priorplot(sol; points = [9, 10, 20])
```
"""
function priorplot end

"""
    solutionplot(sols...; coords = nothing, samples = nothing, sample = nothing, points = nothing, component = nothing, reference = nothing, interval = nothing, nsamples = nothing, quantity = "u", figure = (;), axis = (;), legend = true, kwargs...)

Display one or several solutions. The nature of the unknown is given by the coordinates of its points (rows of `u`: positions, or instants of a single force) and of its samples (columns of `u`: frequencies or instants):

* vector `u`, vector `coords`: curve;
* vector `u`, `n × 2` or `n × 3` matrix `coords`: colored points of the plane or of the space;
* matrix `u`: map points × samples; curves along the samples with `points = [i, j]` (one panel per point); curve along the points, or colored points if `coords` is a matrix, with `sample = j`.

The curves of several solutions are superimposed; the maps and the clouds of points are drawn side by side with a common color range.

Requires Makie: load a backend first, e.g. `using CairoMakie`.

**Inputs**
- `sols` - `InverseSolution`, array (e.g. `sol.weights.W`) or pairs `"name" => solution`
- `coords` - `Nothing`, `AbstractVector` or `AbstractMatrix`: coordinates of the points (one row per point for a matrix), by default their indices
- `samples` - `Nothing` or `AbstractVector`: frequencies or instants, by default the indices of the samples
- `sample` - `Nothing` or `Integer`: index of the sample displayed (required for a matrix `u` with a matrix `coords`)
- `points` - `Nothing`, `Integer` or vector of `Integer`: indices of the points whose curves along the samples are displayed
- `component` - `Function` or tuple of functions (one row of panels each): `real`, `imag`, `abs`, `angle`, or any real function of the entries; by default `abs` for complex solutions, the values themselves for real ones
- `reference` - `Nothing`, `InverseSolution` or array: reference solution (dashed line, or first map)
- `interval` - `Nothing` or `Real`: credibility level of a band around the curves, e.g. `0.95`. It is computed with the quantiles of `component` applied to the posterior samples, for the solutions which have a posterior (`precision = true` or [`Gibbs`](@ref)); not defined for `angle`
- `nsamples` - `Nothing` or `Integer`: number of posterior samples used for the band (see [`posterior_samples`](@ref))
- `quantity` - `String`: name of the unknown in the labels
- `figure`, `axis` - `NamedTuple`: attributes of the `Figure` and of all the `Axis` (e.g. `xlabel`)
- `legend` - `Bool`: legend, or color bar
- `kwargs...`: attributes of the heatmaps or of the points (`colormap`, `colorrange`, `markersize`…)

**Outputs**
- `fig` - `Makie.Figure`

**Example**
```julia
using CairoMakie
solutionplot("Tikhonov" => s1, "ℓ1" => s2; coords = x, reference = uref, axis = (; xlabel = "Position (m)"))
solutionplot(sol; coords = x, component = (real, imag), interval = 0.95)          # credible band
solutionplot(sol; coords = x, samples = freqs)                                    # map
solutionplot(sol; samples = freqs, points = [3, 12])                              # spectra of two points
solutionplot(sol; coords = [x y], sample = 10)                                    # field on a surface
solutionplot(sol.weights.W; coords = x, quantity = "W", axis = (; yscale = log10))  # weights of the last iteration
```
"""
function solutionplot end

"""
    solutionplot!(ax, sols...; coords = nothing, samples = nothing, sample = nothing, points = nothing, component = nothing, reference = nothing, interval = nothing, nsamples = nothing, kwargs...)

Draw solutions (see [`solutionplot`](@ref)) in an existing Makie `Axis` (`Axis3` for points of the space): a single component, a single point, and a single solution for a map or a cloud of points. The curves carry labels, for `axislegend(ax)` or `Legend(fig[...], ax)`.

**Inputs**
- `ax` - `Makie.Axis` or `Makie.Axis3`: target axis
- the other arguments are those of [`solutionplot`](@ref)

**Outputs**
- `ax` - the target axis

**Example**
```julia
using CairoMakie
fig = Figure()
ax = Axis(fig[1, 1], xlabel = "Position (m)", ylabel = "|u| (N)")
solutionplot!(ax, "Tikhonov" => s1, "ℓ1" => s2; coords = x, component = abs)
axislegend(ax)
fig
```
"""
function solutionplot! end

const PLOT_FUNCTIONS = (picardplot, picardplot!, lcurveplot, lcurveplot!, criterionplot, filterplot, filterplot!, convergenceplot, chainplot, priorplot, solutionplot, solutionplot!)

# Hint when the extension is not loaded
function plot_error_hint(io, exc, argtypes, kwargs)
    if exc.f in PLOT_FUNCTIONS && Base.get_extension(@__MODULE__, :SourceEstimationMakieExt) === nothing
        print(io, "\n`", nameof(exc.f), "` is implemented in the Makie extension of SourceEstimation.jl: load a Makie backend first, e.g. `using CairoMakie`.")
    end
end
