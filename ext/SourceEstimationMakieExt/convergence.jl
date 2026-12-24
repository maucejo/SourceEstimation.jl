# Convergence of the iterative algorithms --------------------------------------------------------

# Curves of a panel: matrix with one curve per row, and labels of the curves
struct Panel
    title::String
    values::Matrix{Float64}
    labels::Vector{String}
    log::Bool
end

row(x::AbstractVector) = reshape(Vector{Float64}(x), 1, :)

group_labels(n) = n == 1 ? [""] : ["group $g" for g in 1:n]
const STATISTICS = ["minimum", "median", "maximum"]

# One curve per group selected, or minimum, median and maximum of the groups at each iteration if they are too numerous
const MAX_CURVES = 5
function group_panel(title, X, groups, log)
    n = size(X, 1)
    if groups !== nothing
        all(in(1:n), groups) || throw(ArgumentError("groups = $groups, but the prior has $n group(s)"))
        return Panel(title, X[collect(groups), :], n == 1 ? [""] : ["group $g" for g in groups], log)
    end
    n <= MAX_CURVES && return Panel(title, X, group_labels(n), log)
    return Panel("$title, $n groups", reduce(hcat, [(v = sort(x); [v[1], (v[cld(n, 2)] + v[n ÷ 2 + 1]) / 2, v[end]]) for x in eachcol(X)]), STATISTICS, log)
end
# Element-wise parameters of an ARD prior: minimum, median and maximum
parameter_panel(title, t::SolverTrace, X, groups) =
    any(x -> x isa ARD, t.reg.terms) ? Panel(title, X, STATISTICS, true) : size(X, 1) == 1 ? Panel(title, X, [""], true) : group_panel(title, X, groups, true)

function trace_panels(t::SolverTrace, groups)
    panels = [Panel("Residual ‖y - Hu‖²", row(t.misfit), [""], true), group_panel("Regularization term", t.penalty, groups, true),
              parameter_panel("λ", t, t.λ, groups)]
    # a known noise precision is constant: not displayed
    isempty(t.τn) || all(==(first(t.τn)), t.τn) || push!(panels, Panel("τn", row(t.τn), [""], true))
    isempty(t.τs) || push!(panels, parameter_panel("τs", t, t.τs, groups))
    isempty(t.q) || push!(panels, group_panel("q", t.q, groups, false))
    return panels
end
trace_panels(::Nothing, groups) = Panel[]

# Stopping criterion and trace of the solution, or of one of its samples; without `sample`, the criteria of all the samples of a solution computed frequency by frequency
function convergence_data(sol, ::Nothing)
    histories = haskey(sol.hyper, :history) ? sol.hyper.history : [sol.history]
    return histories, sol.trace isa SolverTrace ? sol.trace : nothing, sol.converged, sol.iterations
end
function convergence_data(sol, j::Integer)
    haskey(sol.hyper, :history) ||
        throw(ArgumentError("the problem was solved as a whole: there is a single history, omit `sample`"))
    j in eachindex(sol.hyper.history) || throw(ArgumentError("sample = $j, but the solution has $(length(sol.hyper.history)) samples"))
    return [sol.hyper.history[j]], sol.trace isa AbstractVector ? sol.trace[j] : nothing, sol.hyper.converged[j], sol.hyper.iterations[j]
end

function convergenceplot(sol::InverseSolution; sample = nothing, groups = nothing, figure = (;), axis = (;), legend::Bool = true)
    is_mcmc(sol.posterior) && throw(ArgumentError("no iteration history for a Gibbs sampler: use `chainplot`"))
    histories, trace, converged, iterations = convergence_data(sol, sample)
    all(isempty, histories) && throw(ArgumentError("direct solution of a quadratic problem: there is no iteration to display"))
    panels = trace_panels(trace, groups isa Integer ? (groups,) : groups)
    n = 1 + length(panels)
    ncols = n == 4 ? 2 : min(n, 3)
    nrows = cld(n, ncols)
    fig = Figure(; size = n == 1 ? (800, 380) : (300 * ncols, 250 * nrows + 40), figure...)
    niter = maximum(length, histories)
    ticks = index_ticks(niter, n == 1 ? 10 : 5)
    title = "Stopping criterion"
    several = length(histories) > 1
    subtitle = several ? "$(length(histories)) samples, " * (converged ? "all converged" : "$(count(!, sol.hyper.converged)) not converged") :
        "$iterations iterations, " * (converged ? "converged" : "not converged")
    ax = Axis(fig[1, 1]; xlabel = n <= ncols ? "Iteration" : "", log_scale(reduce(vcat, histories))..., xticks = ticks, title, subtitle, axis...)
    for h in histories
        isempty(h) || lines!(ax, 1:length(h), positive(h), color = several ? (series_color(ax, 1), 0.4) : series_color(ax, 1))
    end
    for (k, p) in enumerate(panels)
        i, j = panel(k + 1, ncols)
        ax = Axis(fig[i, j]; xlabel = k + 1 > n - ncols ? "Iteration" : "", (p.log ? scale(p.values) : (;))..., xticks = ticks, title = p.title, axis...)
        for (g, label) in enumerate(p.labels)
            lines!(ax, axes(p.values, 2), [isfinite(v) ? v : NaN for v in view(p.values, g, :)], color = series_color(ax, g), label = label)
        end
    end
    # Curves of the panels: groups, extreme values and median of element-wise parameters
    labels = unique(p.labels for p in panels if length(p.labels) > 1)
    if legend && !isempty(labels)
        ax = first(contents(fig[1, 1]))
        Legend(fig[nrows + 1, 1:ncols], [LineElement(color = series_color(ax, g)) for l in labels for g in eachindex(l)], reduce(vcat, labels),
               orientation = :horizontal, framevisible = false)
    end
    return fig
end

is_mcmc(::Any) = false
is_mcmc(::MCMCPosterior) = true
is_mcmc(P::SamplewisePosterior) = is_mcmc(first(P.posteriors))
