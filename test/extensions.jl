# Makie extension ---------------------------------------------------------------------------------
@testset "Plots without Makie: error hint" begin
    ip = ill_posedness(randn(Xoshiro(1), 20, 10), randn(Xoshiro(2), 20))
    err = try picardplot(ip); nothing catch e; e end
    @test err isa MethodError
    @test occursin("using CairoMakie", sprint(showerror, err))
    # all the plotting functions are documented and give the hint
    for f in SourceEstimation.PLOT_FUNCTIONS
        err = try f(1); nothing catch e; e end
        @test occursin("using CairoMakie", sprint(showerror, err))
        @test Base.Docs.hasdoc(SourceEstimation, nameof(f))
    end
end

using Makie
using Statistics: quantile

@testset "Makie extension: Picard plot" begin
    @test Base.get_extension(SourceEstimation, :SourceEstimationMakieExt) !== nothing
    rng = Xoshiro(3)
    H, y = randn(rng, 30, 12), randn(rng, 30)
    ip = ill_posedness(H, y)
    @test picardplot(ip) isa Makie.Figure
    @test picardplot(H, y; legend = false, figure = (; size = (400, 300))) isa Makie.Figure
    @test picardplot(InverseProblem(H, y); R = 0.5I, window = 3, components = :all, smoothed = false) isa Makie.Figure

    ax = Axis(Figure()[1, 1])
    @test picardplot!(ax, ip; components = 5) === ax
    @test length(ax.scene.plots) == 4 + (ip.picard_index > 0)   # σ, β, ratio, noise level, Picard index
    ax2 = Axis(Figure()[1, 1])
    picardplot!(ax2, ip; noise = false, index = false)
    @test length(ax2.scene.plots) == 3
    @test_throws ArgumentError picardplot(ip; components = :first)

    # zero coefficients (rank-deficient operator, no data) are skipped on the log scale
    @test picardplot(ill_posedness([1.0 0; 0 0; 0 0], zeros(3)); components = :all) isa Makie.Figure

    # space–frequency problem: one analysis per sample
    prob = InverseProblem([randn(rng, ComplexF64, 8, 5) for _ in 1:3], randn(rng, ComplexF64, 8, 3))
    @test picardplot(prob; sample = 2) isa Makie.Figure
    @test_throws ArgumentError picardplot(prob)
end

axes_of(fig) = filter(x -> x isa Union{Makie.Axis,Makie.Axis3}, fig.content)
nplots(ax) = length(ax.scene.plots)
ys_first(ax) = last(first(ax.scene.plots[1][1][]))
has_legend(fig) = any(x -> x isa Legend, fig.content)

function plot_problem(T = ComplexF64; ny = 20, nu = 12, seed = 1)
    rng = Xoshiro(seed)
    H = randn(rng, T, ny, nu)
    u = zeros(T, nu); u[[3, 8]] .= [1, -2]
    return InverseProblem(H, H * u .+ 0.1 .* randn(rng, T, ny)), u
end

@testset "Makie extension: choice of the parameter, filter factors" begin
    prob, _ = plot_problem()
    R = 2e-2 * I
    sol = solve(prob, Additive(Lq(1.0); λ = GCV()); R)
    rules = (LCurve(), GCV(), Discrepancy(), UPRE())
    pa = parameter_analysis(prob; rules, R)
    @test lcurveplot(pa) isa Makie.Figure
    fig = lcurveplot(prob, sol; rules = GCV(), R, legend = false)
    @test !has_legend(fig)
    @test nplots(only(axes_of(fig))) == 3                               # curve, rule, solution
    @test nplots(only(axes_of(lcurveplot(prob, sol; rules = GCV(), R, solution = false)))) == 2
    ax = Axis(Figure()[1, 1])
    @test lcurveplot!(ax, prob; rules, R) === ax
    @test nplots(ax) == 1 + count(r -> r.found, pa.rules)
    @test ax.xscale[] === log10 && ax.yscale[] === log10
    # one panel per rule: criterion, selected parameter, target
    fig = criterionplot(prob; rules, R)
    @test length(axes_of(fig)) == 4
    @test [nplots(a) for a in axes_of(fig)] == [1 + r.found + (r.target !== nothing) for r in pa.rules]
    @test length(axes_of(criterionplot(prob, sol; rules = (GCV(),), R))) == 1
    # rule without solution: unreachable discrepancy
    pa = parameter_analysis(prob; rules = Discrepancy(), R = 1e-6 * I)
    @test !only(pa.rules).found
    @test only(axes_of(criterionplot(pa))).subtitle[] == "target not reached"
    @test only(axes_of(lcurveplot(pa))).subtitle[] == "No solution: Discrepancy"
    # filter factors, comparison in the same axis
    fig = filterplot(prob, sol; R)
    @test nplots(only(axes_of(fig))) == 2
    ax = Axis(Figure()[1, 1])
    @test filterplot!(ax, prob, sol; R, effective = false) === ax
    filterplot!(ax, filter_analysis(prob, sol; R); label = "again")
    @test nplots(ax) == 3
    @test ax.scene.plots[1].color[] != ax.scene.plots[2].color[]
end

@testset "Makie extension: convergence and chains" begin
    prob, _ = plot_problem()
    G = Groups(1:6 => Lq(0.8), 7:12 => Lq(1.0))
    @test length(axes_of(convergenceplot(solve(prob, Multiplicative(Lq(1.0)))))) == 1
    fig = convergenceplot(solve(prob, Multiplicative(Lq(1.0)); trace = true))
    @test length(axes_of(fig)) == 4 && !has_legend(fig)
    fig = convergenceplot(solve(prob, Bayesian(G); trace = true))
    @test length(axes_of(fig)) == 7 && has_legend(fig)
    @test [nplots(a) for a in axes_of(fig)] == [1, 1, 2, 2, 1, 2, 2]     # one curve per group
    @test length(axes_of(convergenceplot(solve(prob, Bayesian(G); R = 1e-2 * I, trace = true)))) == 6   # known noise precision
    @test [nplots(a) for a in axes_of(convergenceplot(solve(prob, Bayesian(ARD()); trace = true)))] == [1, 1, 1, 3, 1, 3]
    @test_throws "no iteration" convergenceplot(solve(prob, Additive(Lq(2.0); λ = GCV())))
    # frequency by frequency
    pf = InverseProblem([plot_problem(seed = j)[1].H.H for j in 1:3], reduce(hcat, [plot_problem(seed = j)[1].y for j in 1:3]))
    sf = solve(pf, Multiplicative(Lq(1.0)); trace = true)
    @test nplots(only(axes_of(convergenceplot(sf)))) == 3
    @test length(axes_of(convergenceplot(sf; sample = 2))) == 4
    @test_throws ArgumentError convergenceplot(sf; sample = 4)
    @test_throws ArgumentError convergenceplot(solve(prob, Multiplicative(Lq(1.0))); sample = 1)
    # Gibbs chains
    quiet(f) = with_logger(f, NullLogger())
    alg = Gibbs(nsamples = 50, burnin = 20, nchains = 2, rng = Xoshiro(1))
    sg = quiet(() -> solve(prob, Bayesian(G), alg))
    fig = chainplot(sg)
    @test length(axes_of(fig)) == 10 && has_legend(fig)                  # τn, 2 τs, 2 q; chains and densities
    @test nplots(axes_of(fig)[1]) == 2
    @test length(axes_of(chainplot(sg; parameters = :q, groups = 2))) == 2
    # diagnostics of the sampler in the titles
    rhat_in(ax) = parse(Float64, match(r"R-hat = ([0-9.]+)", ax.title[])[1])
    @test rhat_in(axes_of(chainplot(sg; parameters = :τs, groups = 2))[1]) ≈ sg.hyper.rhat_τs[2] atol = 1e-3
    @test rhat_in(axes_of(chainplot(sg; parameters = :τn))[1]) ≈ sg.hyper.rhat_τn atol = 1e-3
    @test length(axes_of(chainplot(quiet(() -> solve(prob, Bayesian(Lq(1.0); q = SourceEstimation.Fixed()), alg; R = 1e-2 * I))))) == 2   # τs only
    @test length(axes_of(chainplot(quiet(() -> solve(prob, Bayesian(ARD()), alg))))) == 8
    # numerous groups or components: a selection, mentioned on the figure
    notes(fig) = [l.text[] for l in fig.content if l isa Label]
    @test isempty(notes(chainplot(sg)))
    @test only(notes(chainplot(quiet(() -> solve(prob, Bayesian(ARD()), alg))))) == "3 components of smallest precision out of 12"
    G6 = Groups((2i-1:2i => Lq(1.0) for i in 1:6)...)
    s6 = quiet(() -> solve(prob, Bayesian(G6), alg))
    fig = chainplot(s6)
    @test length(axes_of(fig)) == 18 && only(notes(fig)) == "4 groups of largest R-hat out of 6"      # τn, 4 τs, 4 q
    worst = argmax(max.(s6.hyper.rhat_τs, s6.hyper.rhat_q))
    @test any(a -> occursin("τs, group $worst:", a.title[]), axes_of(fig))
    @test length(axes_of(chainplot(s6; groups = 1:6))) == 26 && isempty(notes(chainplot(s6; groups = 1:6)))
    sg.posterior.τs[1, 1] = 1e6 * minimum(sg.posterior.τs[1, :])            # several decades: logarithm
    ax = axes_of(chainplot(sg; parameters = :τs, groups = 1))[1]
    @test startswith(ax.title[], "log₁₀ τs, group 1") && ys_first(ax) ≈ log10(sg.posterior.τs[1, 1])
    m6 = quiet(() -> solve(prob, Bayesian(G6); trace = true))
    fig = convergenceplot(m6)
    @test [nplots(a) for a in axes_of(fig)] == [1, 1, 3, 3, 1, 3, 3]
    @test [last(last(axes_of(fig)[4].scene.plots[k][1][])) for k in 1:3] ≈ [minimum(m6.λ), sum(sort(m6.λ)[3:4]) / 2, maximum(m6.λ)]
    @test [nplots(a) for a in axes_of(convergenceplot(m6; groups = [2, 5]))] == [1, 1, 2, 2, 1, 2, 2]
    @test_throws ArgumentError convergenceplot(m6; groups = 7)
    @test_throws ArgumentError chainplot(sg; parameters = :λ)
    @test_throws ArgumentError chainplot(sg; groups = 3)
    @test_throws ArgumentError chainplot(sg; sample = 1)
    @test_throws "Gibbs" chainplot(solve(prob, Bayesian(Lq(1.0))))
    @test_throws "chainplot" convergenceplot(sg)
    sgf = quiet(() -> solve(pf, Bayesian(Lq(1.0)), alg))
    axf = axes_of(chainplot(sgf; sample = 2))
    @test [rhat_in(a) for a in axf[1:2:end]] ≈ [sgf.hyper.rhat_τn[2], sgf.hyper.rhat_τs[1, 2], sgf.hyper.rhat_q[1, 2]] atol = 1e-3
    @test_throws "sample = j" chainplot(sgf)
end

@testset "Makie extension: prior distribution" begin
    G = Groups(1:6 => Lq(0.8), 7:12 => Lq(1.0))
    for T in (Float64, ComplexF64)
        prob, _ = plot_problem(T)
        fig = priorplot(solve(prob, Bayesian(G)))
        @test length(axes_of(fig)) == 4                                       # densities and standard deviations of 2 groups
        @test nplots(axes_of(fig)[1]) == 5                                    # prior, 2 equivalent laws and values
        @test nplots(axes_of(priorplot(solve(prob, Bayesian(G)); points = [1, 2, 9]))[3]) == 3
        ax = axes_of(priorplot(solve(prob, Bayesian(ARD())); legend = false))[1]
        @test nplots(ax) == 4                                                 # no density of the group
        @test ax.xscale[] === log10 && ax.yscale[] === log10
    end
    prob, _ = plot_problem()
    s6 = with_logger(() -> solve(prob, Bayesian(Groups((2i-1:2i => Lq(1.0) for i in 1:6)...))), NullLogger())
    fig = priorplot(s6)
    @test length(axes_of(fig)) == 8 && any(l -> l isa Label && l.text[] == "4 groups of largest components out of 6", fig.content)
    @test length(axes_of(priorplot(s6; groups = 2))) == 2
    @test_throws ArgumentError priorplot(s6; groups = 7)
    @test_throws ArgumentError priorplot(s6; points = 13)
    # name of the components: u without smoothing operator, L u otherwise
    label(prior; kwargs...) = axes_of(priorplot(solve(prob, Multiplicative(prior)); kwargs...))[1].xlabel[]
    D = diff_operator(12, 1)
    @test label(Lq(1.0)) == "|u|" && label(Lq(1.0; L = D)) == "|Lu|"
    @test label(Lq(1.0; L = D); quantity = "∂u/∂x") == "|∂u/∂x|"
    # components without prior (infinite standard deviation) or set to zero: no Gaussian law
    pa = prior_analysis(solve(prob, Bayesian(ARD())))
    for (std, n) in ((zeros(12), 0), (fill(Inf, 12), 0), ([zeros(11); 1.0], 2))
        fig = priorplot(PriorAnalysis(pa.v, std, pa.rows, pa.τs, pa.q, pa.smoothed); points = 12)
        @test nplots(axes_of(fig)[1]) == n
    end
end

@testset "Makie extension: solutions" begin
    prob, u = plot_problem()
    x, f = range(0, 1; length = 12), 10.0:10:50
    s1 = solve(prob, Additive(Lq(2.0); λ = GCV()); precision = true)
    s2 = solve(prob, Multiplicative(Lq(1.0)))
    data(ax, k) = ax.scene.plots[k][1][]
    ys(ax, k) = last.(data(ax, k))
    # curves: components, comparison, reference
    ax = only(axes_of(solutionplot(s1; coords = x)))
    @test first.(data(ax, 1)) ≈ x && ys(ax, 1) ≈ abs.(s1.u) && ax.ylabel[] == "|u|"
    fig = solutionplot("a" => s1, "b" => s2; coords = x, reference = u, component = (real, imag))
    @test length(axes_of(fig)) == 2 && nplots(axes_of(fig)[1]) == 3 && has_legend(fig)
    @test ys(axes_of(fig)[2], 3) ≈ imag.(s2.u)
    @test only(axes_of(solutionplot(real.(u); axis = (; xlabel = "Time (s)")))).xlabel[] == "Time (s)"
    ax = only(axes_of(solutionplot(s2.weights.W; coords = x, quantity = "W", axis = (; yscale = log10))))   # weights
    @test ys(ax, 1) ≈ vec(s2.weights.W) && ax.ylabel[] == "W"
    # credible band: quantiles of the component of the samples
    sg = with_logger(() -> solve(prob, Bayesian(Lq(1.0)), Gibbs(nsamples = 100, burnin = 20, rng = Xoshiro(1))), NullLogger())
    X = abs.(posterior_samples(sg))
    ax = only(axes_of(solutionplot(sg; coords = x, interval = 0.9)))
    @test last.(ax.scene.plots[1][1][]) ≈ [quantile(X[i, :], 0.05) for i in 1:12]
    @test last.(ax.scene.plots[1][2][]) ≈ [quantile(X[i, :], 0.95) for i in 1:12]
    @test nplots(only(axes_of(solutionplot(s1, s2; interval = 0.9, nsamples = 50)))) == 3   # a single solution has a posterior
    @test_throws "angle" solutionplot(s1; component = angle, interval = 0.9)
    @test_throws "no posterior" solutionplot(s2; interval = 0.9)
    @test_throws ArgumentError solutionplot(s1; interval = 95)
    # maps, spectra, spatial curve
    for U in (randn(Xoshiro(1), 12, 5), randn(Xoshiro(1), ComplexF64, 12, 5))
        g = eltype(U) <: Complex ? abs : identity
        fig = solutionplot(U; coords = x, samples = f)
        @test any(c -> c isa Colorbar, fig.content)
        @test only(axes_of(fig)).scene.plots[1][3][] ≈ permutedims(g.(U))
        fig = solutionplot("a" => U, "b" => 2U; reference = U, component = (real, abs))
        @test length(axes_of(fig)) == 6
        @test axes_of(fig)[1].scene.plots[1].colorrange[] == axes_of(fig)[3].scene.plots[1].colorrange[]
        fig = solutionplot("a" => U, "b" => 2U; coords = x, samples = f, points = [2, 7])
        @test length(axes_of(fig)) == 2 && nplots(axes_of(fig)[1]) == 2
        @test ys(axes_of(fig)[2], 1) ≈ g.(U[7, :])
        @test ys(only(axes_of(solutionplot(U; coords = x, sample = 3))), 1) ≈ g.(U[:, 3])
        # points of the plane and of the space
        for (d, A) in ((2, Makie.Axis), (3, Makie.Axis3))
            C = randn(Xoshiro(2), 12, d)
            ax = only(axes_of(solutionplot(U[:, 1]; coords = C)))
            @test ax isa A && length(data(ax, 1)) == 12
            ax = only(axes_of(solutionplot(U; coords = C, sample = 2, markersize = 5)))
            @test ax.scene.plots[1].color[] ≈ g.(U[:, 2])
            @test_throws "sample = j" solutionplot(U; coords = C)
        end
        @test_throws ArgumentError solutionplot(U; interval = 0.9)
    end
    @test solutionplot(zeros(4, 3)) isa Makie.Figure
    # drawing in an axis
    U = randn(Xoshiro(1), 12, 5)
    ax = Axis(Figure()[1, 1])
    @test solutionplot!(ax, s1, s2; coords = x, component = real) === ax && nplots(ax) == 2
    @test solutionplot!(Axis(Figure()[1, 1]), U; colormap = :viridis) isa Makie.Axis
    @test solutionplot!(Axis3(Figure()[1, 1]), U; coords = randn(12, 3), sample = 1) isa Makie.Axis3
    @test_throws ArgumentError solutionplot!(ax, s1; component = (real, imag))
    @test_throws ArgumentError solutionplot!(ax, U; points = [1, 2])
    @test_throws ArgumentError solutionplot!(ax, U, U)
    @test_throws ArgumentError solutionplot!(ax, U; coords = randn(12, 3), sample = 1)
    # sizes and indices
    @test_throws DimensionMismatch solutionplot(U; coords = 1:3)
    @test_throws DimensionMismatch solutionplot(U; samples = 1:3)
    @test_throws DimensionMismatch solutionplot(U; coords = zeros(3, 2), sample = 1)
    @test_throws DimensionMismatch solutionplot(U, U[:, 1:2])
    @test_throws DimensionMismatch solutionplot(U; reference = U[:, 1])
    @test_throws ArgumentError solutionplot(U; coords = zeros(12, 4), sample = 1)
    @test_throws ArgumentError solutionplot(U; sample = 6)
    @test_throws ArgumentError solutionplot(U; points = 13)
    @test_throws ArgumentError solutionplot(U; points = 1, sample = 1)
    @test_throws ArgumentError solutionplot(U[:, 1]; points = 1)
    @test_throws ArgumentError solutionplot(s1; component = identity)
end

import StructuralVibration as SV

@testset "StructuralVibration extension: state-space convolution matrix" begin
    @test Base.get_extension(SourceEstimation, :SourceEstimationStructuralVibrationExt) !== nothing
    rng = Xoshiro(5)
    # 3-dof spring–mass chain, displacements of the 3 masses
    K = [2.0 -1 0; -1 2 -1; 0 -1 1] .* 1e4
    M = Diagonal([1.0, 2.0, 1.5]) |> Matrix
    Cv = 1e-4 * K + 0.5 * M
    nd, nt, Δt = 3, 40, 2e-3
    t = range(0, step = Δt, length = nt + 1)
    F = zeros(nd, nt + 1)
    F[:, 2:end] = randn(rng, nd, nt)              # zero input at t_0
    Cobs = [Matrix(1.0I, nd, nd) zeros(nd, nd)]   # z = [x; ẋ]
    for alg in (SV.ZOH(), SV.FOH())
        dss = SV.c2d(SV.ss_model(K, M, Cv), Δt, alg)
        H = convolution_matrix(dss, Cobs, nt)
        @test H ≈ convolution_matrix(dss.Ad, (dss.Bdp, dss.Bd), Cobs, nt)
        @test H ≈ convolution_matrix(dss, Cobs, zeros(nd, nd), nt)
        # time solver of StructuralVibration from a zero initial state: samples t_1, …, t_nt
        sol = SV.solve(SV.StateSpaceTimeProblem(K, M, Cv, F, (zeros(nd), zeros(nd)), t), alg; progress = false)
        @test reshape(H * vec(F[:, 2:end]), nd, nt) ≈ sol.u[:, 2:end]
    end
end
