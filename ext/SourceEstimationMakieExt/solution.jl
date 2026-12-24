# Solutions --------------------------------------------------------------------------------------
#
# The nature of the unknown (space, time, frequency) is given by the user through the coordinates of the points (rows of u) and of the samples (columns of u). A solution is reduced to one of three views:
#   Curve - values along the points, or along the samples for a given point
#   Map   - points × samples
#   Cloud - values at points of the plane or of the space (matrix of coordinates, one point per row)

abstract type View end
struct Curve <: View
    x::Vector{Float64}
    index::Vector{CartesianIndex{2}}       # entries of u
    along_samples::Bool
    title::String
end
struct Map <: View
    x::Vector{Float64}                     # samples
    y::Vector{Float64}                     # points
end
struct Cloud{N} <: View
    points::Vector{Point{N,Float64}}
    sample::Int
end

# Solutions given as `sol`, an array or `"name" => sol`
const Solution = Union{InverseSolution,AbstractVecOrMat{<:Number}}
const NamedSolution = Union{Solution,Pair{<:AbstractString,<:Solution}}
struct Source
    name::String
    u::Matrix
    sol::Union{Nothing,InverseSolution}
end
Source(p::Pair) = (s = Source(last(p)); Source(String(first(p)), s.u, s.sol))
Source(sol::InverseSolution) = Source("Solution", as_matrix(sol.u), sol)
Source(u::AbstractVecOrMat{<:Number}) = Source("Solution", as_matrix(u), nothing)

as_matrix(u::AbstractVector) = reshape(collect(u), :, 1)
as_matrix(u::AbstractMatrix) = collect(u)

function sources(args)
    s = [Source(a) for a in args]
    all(x -> size(x.u) == size(s[1].u), s) || throw(DimensionMismatch("the solutions have different sizes: $(join((size(x.u) for x in s), ", "))"))
    return s
end

# Views ---------------------------------------------------------------------------------------------

check_length(x, n, name, what) = length(x) == n || throw(DimensionMismatch("$name has $(length(x)) values, but the solution has $n $what"))

axis_values(::Nothing, n, name, what) = collect(1.0:n)
axis_values(x::AbstractVector{<:Real}, n, name, what) = (check_length(x, n, name, what); Vector{Float64}(x))

function check_sample(sample, ns)
    sample === nothing || sample in 1:ns || throw(ArgumentError("sample = $sample, but the solution has $ns samples"))
    return nothing
end

function views((n, ns), coords::Union{Nothing,AbstractVector{<:Real}}, samples, points, sample)
    check_sample(sample, ns)
    points === nothing || sample === nothing || throw(ArgumentError("`points` (curves along the samples) and `sample` (curve along the points) are exclusive"))
    x = axis_values(coords, n, "coords", "points")
    if points !== nothing
        ns > 1 || throw(ArgumentError("`points` displays curves along the samples: the solution has a single one"))
        idx = points isa Integer ? (points,) : points
        all(in(1:n), idx) || throw(ArgumentError("points = $points, but the solution has $n points"))
        t = axis_values(samples, ns, "samples", "samples")
        name(i) = coords === nothing ? "Point $i" : "Point $i (x = $(short(x[i])))"
        return [Curve(t, [CartesianIndex(i, j) for j in 1:ns], true, name(i)) for i in idx]
    end
    ns > 1 && sample === nothing && return [Map(axis_values(samples, ns, "samples", "samples"), x)]
    j = something(sample, 1)
    return [Curve(x, [CartesianIndex(i, j) for i in 1:n], false, "")]
end

function views((n, ns), coords::AbstractMatrix{<:Real}, samples, points, sample)
    size(coords, 1) == n || throw(DimensionMismatch("coords has $(size(coords, 1)) rows, but the solution has $n points"))
    points === nothing || return views((n, ns), nothing, samples, points, sample)      # curves along the samples: the geometry is not used
    check_sample(sample, ns)
    d = size(coords, 2)
    d in (2, 3) || throw(ArgumentError("coords must be a vector, or a matrix with 2 or 3 columns (one point per row)"))
    ns == 1 || sample !== nothing || throw(ArgumentError("the solution has $ns samples: choose the one displayed on the points with `sample = j`, or curves along the samples with `points = [i, …]`"))
    return [Cloud{d}([Point{d,Float64}(c...) for c in eachrow(coords)], something(sample, 1))]
end

# Components ----------------------------------------------------------------------------------------

default_component(U) = any(u -> eltype(u) <: Complex, U) ? abs : identity
components(::Nothing, U) = (default_component(U),)
components(c::Union{Tuple,AbstractVector}, U) = Tuple(c)
components(c, U) = (c,)

component_label(::typeof(identity), u) = u
component_label(::typeof(real), u) = "Re($u)"
component_label(::typeof(imag), u) = "Im($u)"
component_label(::typeof(abs), u) = "|$u|"
component_label(::typeof(angle), u) = "arg($u) (rad)"
component_label(f, u) = "$(nameof(f))($u)"

function component_values(f, x)
    v = f.(x)
    eltype(v) <: Real || throw(ArgumentError("complex solution: choose `component` among `real`, `imag`, `abs` and `angle`"))
    return Float64.(v)
end

# Colors: symmetric diverging map for signed quantities, cyclic map for a phase, map of the theme otherwise
function color_scale(f::Union{typeof(identity),typeof(real),typeof(imag)}, values)
    v = filter(isfinite, values)
    all(>=(0), v) && return color_scale(nothing, values)
    m = maximum(abs, v)
    return (colormap = :balance, colorrange = (-m, m))
end
color_scale(::typeof(angle), values) = (colormap = :romaO, colorrange = (-Float64(π), Float64(π)))
function color_scale(f, values)
    v = filter(isfinite, values)
    lo, hi = isempty(v) ? (0.0, 1.0) : extrema(v)
    return (; colorrange = lo < hi ? (lo, hi) : (lo - 0.5, hi + 0.5))
end

# Credible band ---------------------------------------------------------------------------------------

# Quantiles of the component of the posterior draws: those of |u| are not the modulus of the bounds of `credible_interval`
function credible_band(s::Source, f, level, X)
    p = ((1 - level) / 2, (1 + level) / 2)
    return c -> begin
        q = [SourceEstimation.sample_quantiles(component_values(f, view(X, I, :)), p) for I in c.index]
        first.(q), last.(q)
    end
end

has_posterior(s::Source) = s.sol !== nothing && s.sol.posterior !== nothing

function posterior_draws(S, interval, nsamples, fs, vs)
    interval === nothing && return fill(nothing, length(S))
    0 < interval < 1 || throw(ArgumentError("interval must be a credibility level in ]0, 1["))
    first(vs) isa Curve || throw(ArgumentError("`interval` is available for curves only: choose `sample = j` or `points = [i, …]`"))
    angle in fs && throw(ArgumentError("no credible band for `angle`: the quantiles of a circular quantity are not defined"))
    any(has_posterior, S) || throw(ArgumentError("no posterior for the credible band: call `solve` with `precision = true` or the `Gibbs` algorithm"))
    return map(S) do s
        has_posterior(s) ? reshape(posterior_samples(s.sol, nsamples), size(s.u)..., :) : nothing
    end
end

# Drawing --------------------------------------------------------------------------------------------

# Curves of all the solutions in the same axis; markers for a small number of points along the space
function draw_curves!(ax, v::Curve, S, f, ref, interval, draws)
    for (k, s) in enumerate(S)
        draws[k] === nothing && continue
        lo, up = credible_band(s, f, interval, draws[k])(v)
        band!(ax, v.x, lo, up, color = (series_color(ax, k), 0.25), label = "$(short(100 * interval)) % interval" * (length(S) > 1 ? ", $(s.name)" : ""))
    end
    ref === nothing || lines!(ax, v.x, component_values(f, ref[v.index]), color = text_color(ax), linestyle = :dash, label = "Reference")
    for (k, s) in enumerate(S)
        x = component_values(f, s.u[v.index])
        if v.along_samples || length(x) > 100
            lines!(ax, v.x, x, color = series_color(ax, k), label = s.name)
        else
            scatterlines!(ax, v.x, x, color = series_color(ax, k), label = s.name)
        end
    end
    return ax
end

field_values(v::Map, u, f) = component_values(f, u)
field_values(v::Cloud, u, f) = component_values(f, u[:, v.sample])

draw_field!(ax, v::Map, z; kwargs...) = heatmap!(ax, v.x, v.y, permutedims(z); kwargs...)
draw_field!(ax, v::Cloud, z; markersize = 14, kwargs...) = scatter!(ax, v.points; color = z, markersize, kwargs...)

# Axes: default attributes of each view
new_axis(pos, v::Curve, coords, samples; kwargs...) =
    Axis(pos; xlabel = v.along_samples ? "Sample" : (coords === nothing ? "Point" : "x"), kwargs...)
new_axis(pos, v::Map, coords, samples; kwargs...) = Axis(pos; xlabel = "Sample", ylabel = coords === nothing ? "Point" : "x", kwargs...)
new_axis(pos, v::Cloud{2}, coords, samples; kwargs...) = Axis(pos; xlabel = "x", ylabel = "y", aspect = DataAspect(), kwargs...)
new_axis(pos, v::Cloud{3}, coords, samples; kwargs...) = Axis3(pos; xlabel = "x", ylabel = "y", zlabel = "z", aspect = :data, protrusions = 60, kwargs...)

function solution_data(args, coords, samples, points, sample, component, reference)
    isempty(args) && throw(ArgumentError("no solution to display"))
    S = sources(args)
    ref = reference === nothing ? nothing : as_matrix(reference isa InverseSolution ? reference.u : reference)
    ref === nothing || size(ref) == size(S[1].u) || throw(DimensionMismatch("reference of size $(size(ref)), solution of size $(size(S[1].u))"))
    U = ref === nothing ? [s.u for s in S] : [[s.u for s in S]; [ref]]
    return S, ref, views(size(S[1].u), coords, samples, points, sample), components(component, U)
end

function solutionplot!(ax::Union{Makie.Axis,Makie.Axis3}, args::NamedSolution...; coords = nothing, samples = nothing, points = nothing, sample = nothing,
                       component = nothing, reference = nothing, interval = nothing, nsamples = nothing, kwargs...)
    S, ref, vs, fs = solution_data(args, coords, samples, points, sample, component, reference)
    length(fs) == 1 || throw(ArgumentError("a single `component` can be drawn in an axis: use `solutionplot`"))
    length(vs) == 1 || throw(ArgumentError("a single point can be drawn in an axis: use `solutionplot`"))
    v, f = only(vs), only(fs)
    draws = posterior_draws(S, interval, nsamples, fs, vs)
    if v isa Curve
        isempty(kwargs) || throw(ArgumentError("unsupported keywords for curves: $(join(keys(kwargs), ", "))"))
        return draw_curves!(ax, v, S, f, ref, interval, draws)
    end
    v isa Cloud{3} && ax isa Makie.Axis && throw(ArgumentError("points of the space: an `Axis3` is required"))
    length(S) == 1 && ref === nothing || throw(ArgumentError("a single map can be drawn in an axis: use `solutionplot`"))
    z = field_values(v, S[1].u, f)
    draw_field!(ax, v, z; color_scale(f, z)..., kwargs...)
    return ax
end

function solutionplot(args::NamedSolution...; coords = nothing, samples = nothing, points = nothing, sample = nothing, component = nothing,
                      reference = nothing, interval = nothing, nsamples = nothing, quantity::AbstractString = "u",
                      figure = (;), axis = (;), legend::Bool = true, kwargs...)
    S, ref, vs, fs = solution_data(args, coords, samples, points, sample, component, reference)
    draws = posterior_draws(S, interval, nsamples, fs, vs)
    return solution_figure(first(vs), vs, S, ref, fs, draws; coords, samples, interval, quantity, figure, axis, legend, kwargs...)
end

# Curves: one row per component, one column per point, the solutions being superimposed
function solution_figure(::Curve, vs, S, ref, fs, draws; coords, samples, interval, quantity, figure, axis, legend)
    nr, nc = length(fs), length(vs)
    fig = Figure(; size = (nc == 1 ? 800 : 420 * nc, (nr == 1 ? 340 : 260 * nr) + 40), figure...)
    axs = map(Iterators.product(enumerate(fs), enumerate(vs))) do ((i, f), (j, v))
        labels = (; ylabel = j == 1 ? component_label(f, quantity) : "", title = i == 1 ? v.title : "")
        ax = new_axis(fig[i, j], v, coords, samples; labels..., (i < nr ? (; xlabel = "") : (;))..., axis...)
        i < nr && (ax.xlabel = "")
        draw_curves!(ax, v, S, f, ref, interval, draws)
    end
    nplots = length(axs[1].scene.plots)
    legend && (length(S) > 1 || ref !== nothing || interval !== nothing) &&
        Legend(fig[nr + 1, 1:nc], axs[1], orientation = :horizontal, nbanks = cld(nplots, 4), framevisible = false)
    return fig
end

# Maps and clouds of points: one row per component (common color range), one column per solution, the reference first
function solution_figure(v::Union{Map,Cloud}, vs, S, ref, fs, draws; coords, samples, interval, quantity, figure, axis, legend, kwargs...)
    fields = ref === nothing ? S : [Source("Reference", ref, nothing); S]
    nr, nc = length(fs), length(fields)
    fig = Figure(; size = (nc == 1 ? 640 : 340 * nc + 100, 340 * nr), figure...)
    for (i, f) in enumerate(fs)
        zs = [field_values(v, s.u, f) for s in fields]
        scale = merge(color_scale(f, reduce(vcat, vec.(zs))), values(kwargs))
        for (j, (s, z)) in enumerate(zip(fields, zs))
            ax = new_axis(fig[i, j], v, coords, samples; title = nc > 1 && i == 1 ? s.name : "", axis...)
            i < nr && (ax.xlabel = "")
            j > 1 && ax isa Makie.Axis && (ax.ylabel = "")
            pl = draw_field!(ax, v, z; scale...)
            legend && j == nc && Colorbar(fig[i, nc + 1], pl, label = component_label(f, quantity))
        end
    end
    return fig
end
