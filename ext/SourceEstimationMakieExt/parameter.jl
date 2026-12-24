# Choice of the regularization parameter --------------------------------------------------------

# One marker per rule, of decreasing size: rules selecting the same parameter remain visible
const RULE_MARKERS = (:circle, :rect, :diamond, :utriangle, :dtriangle, :pentagon, :hexagon, :xcross)

function lcurveplot!(ax::Makie.Axis, pa::ParameterAnalysis; solution::Bool = true)
    lines!(ax, positive(pa.misfit), positive(pa.seminorm), color = text_color(ax), label = "L-curve")
    found = [r for r in pa.rules if r.found]
    for (i, r) in enumerate(found)
        scatter!(ax, positive([r.misfit]), positive([r.seminorm]), color = series_color(ax, i), marker = RULE_MARKERS[mod1(i, length(RULE_MARKERS))],
                 markersize = max(20 - 2 * (i - 1), 10), label = "$(r.name), λ = $(short(r.λ))")
    end
    if solution && pa.solution !== nothing
        s = pa.solution
        scatter!(ax, positive([s.misfit]), positive([s.seminorm]), color = :transparent, strokecolor = text_color(ax), strokewidth = 2,
                 markersize = 26, label = "Solution, λ = $(short(s.λ))")
    end
    for (scale, x) in ((:xscale, pa.misfit), (:yscale, pa.seminorm))
        any(v -> v > 0, x) || continue
        getproperty(ax, scale)[] === log10 && continue
        reset_limits!(ax)
        setproperty!(ax, scale, log10)
    end
    return ax
end

function lcurveplot(pa::ParameterAnalysis; figure = (;), axis = (;), legend::Bool = true, solution::Bool = true)
    fig = Figure(; size = (800, 440), figure...)
    missed = [r.name for r in pa.rules if !r.found]
    ticks = (; (k => decades(filter(>(0), x)) for (k, x) in (:xticks => pa.misfit, :yticks => pa.seminorm) if wide_range(filter(>(0), x)))...)
    note = isempty(missed) ? (;) : (; subtitle = "No solution: " * join(missed, ", "))
    ax = Axis(fig[1, 1]; xlabel = "Residual ‖y - Hu‖²", ylabel = pa.solution === nothing ? "Solution norm ‖Lu‖²" : "Weighted norm ‖W½ Lu‖²", note..., ticks..., axis...)
    lcurveplot!(ax, pa; solution)
    legend && Legend(fig[1, 2], ax, framevisible = false)
    return fig
end

rule_status(r) = r.bound ? "λ = $(short(r.λ)) (search bound)" : r.found ? "λ = $(short(r.λ))" :
    r.target === nothing ? "no optimum in the search range" : "target not reached"

function criterionplot(pa::ParameterAnalysis; figure = (;), axis = (;), legend::Bool = true)
    n = length(pa.rules)
    ncols = n == 4 ? 2 : min(n, 3)
    nrows = cld(n, ncols)
    fig = Figure(; size = (max(280 * ncols, 480), 260 * nrows + 50 * legend), figure...)
    for (k, r) in enumerate(pa.rules)
        i, j = panel(k, ncols)
        ax = Axis(fig[i, j]; xscale = log10, xticks = decades(pa.λ), scale([r.values; something(r.target, r.values[1])])...,
                  xlabel = k > n - ncols ? "λ" : "", ylabel = r.quantity, title = r.name,
                  subtitle = rule_status(r), axis...)
        lines!(ax, pa.λ, [isfinite(v) ? v : NaN for v in r.values], color = series_color(ax, 1))
        r.target === nothing || hlines!(ax, [r.target], color = text_color(ax), linestyle = :dash)
        r.found && vlines!(ax, [r.λ], color = series_color(ax, 2), linestyle = :dash)
        pa.solution === nothing || vlines!(ax, [pa.solution.λ], color = text_color(ax), linestyle = :dot)
    end
    if legend
        ax = first(contents(fig[1, 1]))
        entries = Pair{String,Any}["Criterion" => LineElement(color = series_color(ax, 1))]
        any(r -> r.found, pa.rules) && push!(entries, "Selected λ" => LineElement(color = series_color(ax, 2), linestyle = :dash))
        any(r -> r.target !== nothing, pa.rules) && push!(entries, "Target" => LineElement(color = text_color(ax), linestyle = :dash))
        pa.solution === nothing || push!(entries, "λ of the solution" => LineElement(color = text_color(ax), linestyle = :dot))
        Legend(fig[nrows + 1, 1:ncols], last.(entries), first.(entries), orientation = :horizontal, framevisible = false)
    end
    return fig
end

# From a problem, and possibly a solution: keywords of `parameter_analysis`, the other ones for the plot
const ANALYSIS_KEYWORDS = (:rules, :prior, :R, :sample, :npoints, :λrange)
function split_keywords(kwargs)
    kw = values(kwargs)
    analysis = filter(in(ANALYSIS_KEYWORDS), keys(kw))
    return NamedTuple{analysis}(kw), Base.structdiff(kw, NamedTuple{analysis})
end
for f in (:lcurveplot, :criterionplot)
    @eval function $f(prob::InverseProblem, sol::InverseSolution...; kwargs...)
        analysis, plot = split_keywords(kwargs)
        return $f(parameter_analysis(prob, sol...; analysis...); plot...)
    end
end
function lcurveplot!(ax::Makie.Axis, prob::InverseProblem, sol::InverseSolution...; kwargs...)
    analysis, plot = split_keywords(kwargs)
    return lcurveplot!(ax, parameter_analysis(prob, sol...; analysis...); plot...)
end

# Filter factors --------------------------------------------------------------------------------

function filterplot!(ax::Makie.Axis, fa::FilterAnalysis; label = "Filter factors", effective::Bool = true, color = nothing)
    f = [ones(fa.nfree); fa.factors]
    c = color === nothing ? series_color(ax, 1 + count(p -> p isa ScatterLines, ax.scene.plots)) : color
    scatterlines!(ax, eachindex(f), f, color = c, label = label)
    effective && vlines!(ax, [fa.effective], color = c, linestyle = :dot, label = "Effective number, $(short(fa.effective))")
    return ax
end

function filterplot(fa::FilterAnalysis; figure = (;), axis = (;), legend::Bool = true, kwargs...)
    fig = Figure(; size = (800, 380), figure...)
    ax = Axis(fig[1, 1]; xlabel = "Component i", ylabel = "Filter factor", xticks = index_ticks(fa.nfree + length(fa.factors)), limits = (nothing, (-0.05, 1.05)),
              title = "$(short(fa.effective)) effective parameters for $(fa.ndata) data and $(fa.nunknowns) unknowns", axis...)
    filterplot!(ax, fa; kwargs...)
    legend && Legend(fig[2, 1], ax, orientation = :horizontal, framevisible = false)
    return fig
end

filterplot(prob::InverseProblem, sol::InverseSolution; R = nothing, sample = nothing, kwargs...) =
    filterplot(filter_analysis(prob, sol; R, sample); kwargs...)
filterplot!(ax::Makie.Axis, prob::InverseProblem, sol::InverseSolution; R = nothing, sample = nothing, kwargs...) =
    filterplot!(ax, filter_analysis(prob, sol; R, sample); kwargs...)
