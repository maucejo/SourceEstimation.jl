# Prior distribution at the solution --------------------------------------------------------------

# Groups displayed: all of them, or the 4 ones containing the largest components
function prior_groups(pa, groups)
    n = length(pa.rows)
    if groups !== nothing
        all(in(1:n), groups) || throw(ArgumentError("groups = $groups, but the prior has $n group(s)"))
        return collect(groups), ""
    end
    n <= MAX_GROUPS && return collect(1:n), ""
    return sort(partialsortperm([maximum(abs, view(pa.v, r)) for r in pa.rows], 1:MAX_GROUPS; rev = true)), "$MAX_GROUPS groups of largest components out of $n"
end

# Components whose equivalent Gaussian law is drawn: by default, the largest one of the group and the median one
function prior_components(pa, rows, points)
    points === nothing || return filter(in(rows), points)
    order = sortperm(abs.(view(pa.v, rows)); rev = true)
    return unique(rows[order[[1, cld(end, 2)]]])
end

# Densities as functions of the modulus, on logarithmic scales: the standard deviations cover several decades for a sparse prior. A Gaussian law is then a plateau falling beyond its standard deviation
function draw_densities!(ax, pa, g, components)
    F = SourceEstimation.field(eltype(pa.v))
    rows = pa.rows[g]
    proper(x) = isfinite(x) && x > 0
    stds = filter(proper, pa.std[rows])
    isempty(stds) && return ax          # no Gaussian law: components without prior, or set to zero
    xmax = max(1.5 * maximum(abs, view(pa.v, rows)), 4 * maximum(stds))
    xmin = minimum(stds) / 10
    r = exp10.(range(log10(xmin), log10(xmax); length = 600))
    density(τ, q) = SourceEstimation.prior_density.(Ref(F), r, τ, q)
    group = isnan(pa.q[g]) ? Float64[] : density(pa.τs[g], pa.q[g])
    isempty(group) || lines!(ax, r, positive(group), color = text_color(ax), linewidth = 3, label = "Prior of the group")
    drawn = filter(i -> proper(pa.std[i]), components)
    gaussians = [density(1 / pa.std[i]^2, 2.0) for i in drawn]
    for (k, i) in enumerate(drawn)
        color = series_color(ax, k)
        lines!(ax, r, positive(gaussians[k]), color = color, label = "Component $i")
        a = abs(pa.v[i])
        vlines!(ax, [a > 0 ? a : NaN], color = color, linestyle = :dot)
    end
    # from the tail of the prior of the group, or the plateau of the widest law, to the largest value
    curves = isempty(group) ? gaussians : [[group]; gaussians]
    isempty(curves) && return ax
    bottom = minimum(first, curves) / 100
    limits!(ax, (xmin, xmax), (isempty(group) || group[end] == 0 ? bottom : min(bottom, group[end]), 5 * maximum(first, curves)))
    return ax
end

function priorplot(pa::PriorAnalysis; groups = nothing, points = nothing, quantity::Union{Nothing,AbstractString} = nothing, figure = (;), axis = (;), legend::Bool = true)
    quantity = something(quantity, pa.smoothed ? "Lu" : "u")
    selected, note = prior_groups(pa, groups isa Integer ? (groups,) : groups)
    points = points isa Integer ? (points,) : points
    points === nothing || all(in(eachindex(pa.v)), points) || throw(ArgumentError("points = $points, but there are $(length(pa.v)) components"))
    n = length(selected)
    fig = Figure(; size = (900, 330 * n + 10), figure...)
    for (k, g) in enumerate(selected)
        rows = pa.rows[g]
        name = length(pa.rows) == 1 ? "" : "Group $g"
        law = isnan(pa.q[g]) ? "" : "τs = $(short(pa.τs[g])), q = $(short(pa.q[g]))"
        title = join(filter(!isempty, [name, law]), ": ")
        ax = Axis(fig[2k - 1, 1]; xlabel = k == n ? "|$quantity|" : "", ylabel = "Prior density", xscale = log10, yscale = log10, title, axis...)
        draw_densities!(ax, pa, g, prior_components(pa, rows, points))
        legend && !isempty(ax.scene.plots) && Legend(fig[2k, 1], ax, orientation = :horizontal, framevisible = false, nbanks = cld(length(ax.scene.plots), 6))
        # attraction to zero of each component
        values = [positive(view(pa.std, rows)); positive(abs.(view(pa.v, rows)))]
        axs = Axis(fig[2k - 1, 2]; xlabel = k == n ? "Component i" : "", scale(filter(isfinite, values))..., title = k == 1 ? "Equivalent standard deviation" : "")
        scatterlines!(axs, rows, positive(view(pa.std, rows)), color = text_color(axs), markersize = 6, label = "Standard deviation")
        scatter!(axs, rows, positive(abs.(view(pa.v, rows))), color = series_color(axs, 1), marker = :diamond, label = "|$quantity|")
        legend && k == n && Legend(fig[2n, 2], axs, orientation = :horizontal, framevisible = false)
    end
    isempty(note) || Label(fig[0, 1:2], note, halign = :left, tellwidth = false)
    return fig
end

priorplot(sol::InverseSolution; sample = nothing, kwargs...) = priorplot(prior_analysis(sol; sample); kwargs...)
