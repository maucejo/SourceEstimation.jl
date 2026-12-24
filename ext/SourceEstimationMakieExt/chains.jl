# Markov chains of the Gibbs sampler -------------------------------------------------------------

chains(P::MCMCPosterior, ::Nothing) = P
chains(::MCMCPosterior, sample) = throw(ArgumentError("the problem was solved as a whole: there is a single set of chains, omit `sample`"))
chains(P::SamplewisePosterior{<:MCMCPosterior}, ::Nothing) =
    throw(ArgumentError("one set of chains per sample (frequency-by-frequency resolution): choose one with `sample = j`, 1 ≤ j ≤ $(length(P.posteriors))"))
chains(P::SamplewisePosterior{<:MCMCPosterior}, j::Integer) =
    j in eachindex(P.posteriors) ? P.posteriors[j] : throw(ArgumentError("sample = $j, but the solution has $(length(P.posteriors)) samples"))
chains(P, sample) = throw(ArgumentError("`chainplot` displays the chains of the `Gibbs` algorithm: this solution has none (see `convergenceplot` for the iterative algorithms)"))

# Groups displayed, and note telling which ones when a part of them is selected by default: for an ARD prior, the 3 components of smallest precision (the most active ones); for more than 4 groups, the 4 ones of largest R̂ (the least converged ones)
const MAX_COMPONENTS = 3
const MAX_GROUPS = 4
function displayed_groups(sol, P, groups, sample, ard)
    n = size(P.τs, 1)
    if groups !== nothing
        all(in(1:n), groups) || throw(ArgumentError("groups = $groups, but the prior has $n $(ard ? "components" : "groups")"))
        return groups, ""
    elseif ard && n > MAX_COMPONENTS
        return sort(partialsortperm([sum(log, x) for x in eachrow(P.τs)], 1:MAX_COMPONENTS)), "$MAX_COMPONENTS components of smallest precision out of $n"
    elseif !ard && n > MAX_GROUPS
        rhat(key, g) = (r = diagnostic(sol, key, g, n, sample); isnan(r) ? -Inf : r)          # NaN: fixed hyperparameter
        return sort(partialsortperm([max(rhat(:rhat_τs, g), rhat(:rhat_q, g)) for g in 1:n], 1:MAX_GROUPS; rev = true)), "$MAX_GROUPS groups of largest R-hat out of $n"
    end
    return 1:n, ""
end

# Diagnostics computed by the sampler, stored in `sol.hyper` with the samples in the last dimension. They are not recomputed from the chains: those of τs are defined in the normalized units of the sampler, whose conversion depends on the draws of q
function diagnostic(sol, key, g, n, sample)
    d = getproperty(sol.hyper, key)
    return d isa Real ? d : vec(d)[(something(sample, 1) - 1) * n + g]
end

is_fixed(x) = all(==(first(x)), x)

function chain_rows(P, parameters, groups, ard)
    all(in((:τn, :τs, :q)), parameters) || throw(ArgumentError("parameters must be chosen among :τn, :τs and :q"))
    rows = Tuple{String,Vector{Float64},Symbol,Int,Int}[]       # title, draws, hyperparameter, row, number of rows
    :τn in parameters && push!(rows, ("τn", P.τn, :τn, 1, 1))
    for (name, X) in ((:τs, P.τs), (:q, P.q))
        name in parameters && !isempty(X) || continue
        for g in groups
            x = X[g, :]
            # precisions covering several decades (always for the element-wise ones, heavy-tailed): decimal logarithm
            decades = name === :τs && (ard || maximum(x) > 1e3 * minimum(x))
            label = decades ? "log₁₀ $name" : "$name"
            title = ard ? "$label, component $g" : size(X, 1) == 1 ? label : "$label, group $g"
            push!(rows, (title, decades ? log10.(x) : x, name, g, size(X, 1)))
        end
    end
    filter!(r -> !is_fixed(r[2]), rows)
    isempty(rows) && throw(ArgumentError("no sampled hyperparameter to display: the selected ones are fixed"))
    return rows
end

function chainplot(sol::InverseSolution; sample = nothing, groups = nothing, parameters = (:τn, :τs, :q), figure = (;), axis = (;), legend::Bool = true)
    P = chains(sol.posterior, sample)
    ard = isempty(P.q)
    parameters = parameters isa Symbol ? (parameters,) : parameters
    selected, note = displayed_groups(sol, P, groups isa Integer ? (groups,) : groups, sample, ard)
    rows = chain_rows(P, parameters, selected, ard)
    m = P.nchains
    fig = Figure(; size = (800, 190 * length(rows) + 60), figure...)
    for (i, (name, x, parameter, g, n)) in enumerate(rows)
        X = reshape(x, :, m)                             # one chain per column
        rhat, ess = (diagnostic(sol, Symbol(d, parameter), g, n, sample) for d in (:rhat_, :ess_))
        last_row = i == length(rows)
        title = "$name: R-hat = $(round(rhat; digits = 3)), ESS = $(isfinite(ess) ? round(Int, ess) : ess)"
        ax = Axis(fig[i, 1]; xlabel = last_row ? "Draw" : "", title, titlealign = :left, axis...)
        axd = Axis(fig[i, 2]; xlabel = last_row ? "Density" : "", xticklabelsvisible = false, xticksvisible = false)
        for c in 1:m
            color = series_color(ax, c)
            lines!(ax, axes(X, 1), X[:, c], color = (color, 0.7), linewidth = 0.7, label = "Chain $c")
            is_fixed(view(X, :, c)) || density!(axd, X[:, c], direction = :y, color = (color, 0.12), strokecolor = color, strokewidth = 1.5)
        end
        linkyaxes!(ax, axd)
        hideydecorations!(axd, grid = false)
        if legend && last_row && m > 1
            Legend(fig[i + 1, 1:2], [LineElement(color = series_color(ax, c), linewidth = 2) for c in 1:m], ["Chain $c" for c in 1:m],
                   orientation = :horizontal, framevisible = false)
        end
    end
    colsize!(fig.layout, 1, Relative(0.75))
    any(r -> r[3] !== :τn, rows) && !isempty(note) && Label(fig[0, 1:2], note, halign = :left, tellwidth = false)
    return fig
end
