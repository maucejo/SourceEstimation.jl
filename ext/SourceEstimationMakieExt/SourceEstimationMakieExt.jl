"""
Makie extension of SourceEstimation.jl: plotting functions, loaded automatically with Makie or
one of its backends (CairoMakie, GLMakie, WGLMakie).
"""
module SourceEstimationMakieExt

using SourceEstimation
using SourceEstimation: IllPosedness, InverseProblem, InverseSolution, ParameterAnalysis, FilterAnalysis, PriorAnalysis, SolverTrace, MCMCPosterior, SamplewisePosterior
import SourceEstimation: picardplot, picardplot!, lcurveplot, lcurveplot!, criterionplot, filterplot, filterplot!,
                         convergenceplot, chainplot, priorplot, solutionplot, solutionplot!
using Makie

# Common helpers --------------------------------------------------------------------------------

# Values that cannot be drawn on a logarithmic scale are skipped (NaN)
positive(x) = [v > 0 && isfinite(v) ? Float64(v) : NaN for v in x]

# Logarithmic scale only for positive data covering more than two decades
wide_range(x) = (v = filter(isfinite, x); !isempty(v) && minimum(v) > 0 && maximum(v) > 100 * minimum(v))

# Colors of the active theme: i-th color of the palette, color of the text (references)
series_color(ax, i) = (colors = ax.scene.theme.palette.color[]; colors[mod1(i, length(colors))])
text_color(ax) = ax.scene.theme.textcolor[]

# Integer ticks for an index, about `count` of them
function index_ticks(n, count = 10)
    step = max(1, ceil(Int, n / count))
    step = step <= 2 ? step : step <= 5 ? 5 : 10 * ceil(Int, step / 10)
    return 1:step:max(n, 1)
end

function short(x)
    r = round(x; sigdigits = 3)
    return isinteger(r) && abs(r) < 1e6 ? string(Int(r)) : sprint(print, r; context = :compact => true)
end

# Logarithmic scale with one tick per decade for the wide ranges, linear scale otherwise
scale(x) = wide_range(x) ? (; yscale = log10, yticks = decades(filter(isfinite, x))) : (; yscale = identity)
function decades(x)
    lo, hi = floor(Int, log10(minimum(x))), ceil(Int, log10(maximum(x)))
    return LogTicks(lo:cld(hi - lo, 5):hi)
end
# Always logarithmic (stopping criterion)
log_scale(x) = (v = filter(>(0), x); wide_range(v) ? scale(v) : (; yscale = isempty(v) ? identity : log10))

# Panels on a grid of at most `ncols` columns
panel(k, ncols) = (fld1(k, ncols), mod1(k, ncols))

include("picard.jl")
include("parameter.jl")
include("convergence.jl")
include("chains.jl")
include("prior.jl")
include("solution.jl")

end
