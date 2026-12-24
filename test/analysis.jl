# Trace of the iterations, analysis of the regularization parameter, filter factors

function analysis_problem(; ny = 20, nu = 12, T = ComplexF64, seed = 1)
    rng = Xoshiro(seed)
    H = randn(rng, T, ny, nu) * Diagonal(exp10.(range(0, -1.5; length = nu)))
    u = zeros(T, nu); u[[3, 8]] .= [1, -2]
    return H, H * u .+ 0.02 .* randn(rng, T, ny)
end

const ANALYSIS_GROUPS = Groups(1:6 => Lq(0.8), 7:12 => Lq(2.0; L = diff_operator(6, 1; npts = 2)))
# without operator: with multiple parameters, the parameter of a smoothed quadratic group that becomes constant diverges (‖L u‖ → 0)
const ANALYSIS_LQ_GROUPS = Groups(1:6 => Lq(0.8), 7:12 => Lq(1.0))
const TRACED = (Additive(Lq(2.0); λ = GCV()), Additive(Lq(1.0); λ = GCV()), Additive(ANALYSIS_GROUPS; λ = [0.01, 0.1]),
                Multiplicative(Lq(1.0)), Multiplicative(ANALYSIS_LQ_GROUPS; multiparameter = true),
                Bayesian(Lq(1.0)), Bayesian(ANALYSIS_GROUPS), Bayesian(ARD()))

@testset "Trace of the iterations" begin
    IP = SourceEstimation
    for T in (Float64, ComplexF64), ny in (20, 9), f in TRACED
        H, y = analysis_problem(; T, ny)
        prob = InverseProblem(H, y)
        σ2 = 4e-4
        quiet(g) = with_logger(g, NullLogger())
        s0 = quiet(() -> solve(prob, f; R = σ2 * I))
        s = quiet(() -> solve(prob, f; R = σ2 * I, trace = true))
        t, w = s.trace, s.weights
        @test s0.trace === nothing && t isa SolverTrace && w isa SolverWeights && s0.weights.D == w.D
        @test s.u == s0.u && s.λ == s0.λ && s.history == s0.history       # same iterations
        n = max(s.iterations, 1)
        @test length(t.misfit) == size(t.penalty, 2) == size(t.λ, 2) == n
        # λ = τs / τn and D = λW, computed on demand
        @test w.λ ≈ s.λ .* ones(size(w.λ)) ≈ s.hyper.τs ./ s.hyper.τn
        @test propertynames(w) == (:W, :λ, :D, :reg) && !(:D in fieldnames(SolverWeights))
        # last iteration, in the units of the problem
        @test t.misfit[end] ≈ sum(abs2, y - H * s.u) / σ2 rtol = 1e-8 atol = 1e-20   # interpolated data: rounding errors
        terms = f.prior isa Groups ? [(r, term) for (r, term) in zip(f.prior.rows, f.prior.terms)] : [(1:12, f.prior)]
        for (g, (r, term)) in enumerate(terms)
            v = term.L isa AbstractMatrix ? term.L * s.u[r] : s.u[r]
            q = f isa Bayesian && !(term isa ARD) ? s.hyper.q[g] : term isa ARD ? 2.0 : term.q
            @test t.penalty[g, end] ≈ sum(x -> abs(x)^q, v) rtol = 1e-8
        end
        if f.prior isa ARD
            @test all(isone, w.W) && w.D ≈ reshape(s.λ, :, 1)
            @test t.λ[:, end] ≈ [minimum(s.λ), sort(vec(s.λ))[6] / 2 + sort(vec(s.λ))[7] / 2, maximum(s.λ)]
        else
            @test t.λ[:, end] ≈ vcat(s.λ)
        end
        if f isa Bayesian
            @test t.τn[end] ≈ s.hyper.τn
            f.prior isa ARD || @test t.τs[:, end] ≈ s.hyper.τs && t.q[:, end] ≈ s.hyper.q
        else
            @test isempty(t.τn) && isempty(t.τs) && isempty(t.q)
        end
        # the solution is that of the weighted problem of the last iteration
        L = Matrix(IP.global_operator(IP.linear_cache(prob), IP.MatrixSmoothing(sparse(t.reg.L isa IP.IdentitySmoothing ? 1.0I(12) : t.reg.L.L))))
        # influence operator y ↦ u; Woodbury form when the parameter vanishes (under-determined multiplicative problems, L = I): the normal equations are then singular
        d = vec(w.D)
        G = maximum(d) > 1e-12 ? (H' * H / σ2 + L' * Diagonal(d) * L) \ (H' / σ2) :
            (S = maximum(d) ./ d; Diagonal(S) * H' / (H * Diagonal(S) * H' + σ2 * maximum(d) * I))
        @test G * y ≈ s.u rtol = 1e-6
        # filter factors: trace of the influence matrix
        fa = filter_analysis(prob, s; R = σ2 * I)
        @test fa.effective ≈ real(tr(H * G)) rtol = 1e-6
        @test issorted(fa.γ; rev = true) && all(0 .<= fa.factors .<= 1)
    end
    # weights of an ℓq term, and units
    for T in (Float64, ComplexF64), f in (Multiplicative(Lq(0.5)), Bayesian(Lq(1.0)))
        H, y = analysis_problem(; T)
        s = solve(InverseProblem(H, y), f; trace = true)
        q = f isa Bayesian ? only(s.hyper.q) : 0.5
        i = argmax(abs.(s.u))
        @test s.weights.W[i] ≈ (T <: Real ? 1 : q / 2) * abs(s.u[i])^(q - 2) rtol = 1e-5
        @test s.weights.D ≈ (s.weights.D[1] / s.weights.W[1]) .* s.weights.W
        sb = solve(InverseProblem(1e3 .* H, y), f; trace = true)               # u → u / 1000
        @test sb.weights.W ≈ s.weights.W .* 1e-3^(q - 2) rtol = 1e-4
        @test sb.trace.misfit ≈ s.trace.misfit rtol = 1e-4
    end
    H, y = analysis_problem()
    # one trace per frequency, or a single one for a coupled or an assembled problem
    Hs = [analysis_problem(seed = j)[1] for j in 1:3]
    Y = reduce(hcat, [analysis_problem(seed = j)[2] for j in 1:3])
    prob = InverseProblem(Hs, Y)
    s = solve(prob, Multiplicative(Lq(1.0)); trace = true)
    @test s.trace isa Vector && length(s.trace) == 3
    @test s.trace[2].misfit[end] ≈ sum(abs2, Y[:, 2] - Hs[2] * s.u[:, 2])
    @test filter_analysis(prob, s; sample = 2).effective ≈ filter_analysis(InverseProblem(Hs[2], Y[:, 2]), solve(InverseProblem(Hs[2], Y[:, 2]), Multiplicative(Lq(1.0)); trace = true)).effective
    @test_throws ArgumentError filter_analysis(prob, s)
    @test_throws ArgumentError filter_analysis(prob, s; sample = 4)
    s = solve(prob, Multiplicative(Lpq(2, 1)); trace = true)
    @test s.trace isa SolverTrace && size(s.weights.W) == (12, 3)
    @test filter_analysis(prob, s).ndata == 60
    @test_throws ArgumentError filter_analysis(prob, s; sample = 1)
    s = solve(prob, Multiplicative(Lpq(2, 1; Lc = diff_operator(3, 1; npts = 2))); trace = true)
    @test s.trace isa SolverTrace
    @test_throws ArgumentError filter_analysis(prob, s)
    # diverging parameter, Gibbs sampler
    p = InverseProblem(H, y)
    s = solve(p, Multiplicative(Lq(1.0)))
    s.weights.W[1] = Inf
    @test_throws "infinite weights" filter_analysis(p, s)
    alg = Gibbs(nsamples = 20, burnin = 5, nchains = 1, rng = Xoshiro(1))
    sg = @test_logs (:warn, r"trace = true") match_mode = :any solve(p, Bayesian(Lq(2.0); q = Fixed()), alg; trace = true)
    @test sg.trace === nothing && sg.weights === nothing
    @test_throws "no weights" filter_analysis(p, sg)
    @test_throws "no weights" prior_analysis(sg)
end

@testset "Analysis of the regularization parameter" begin
    H, y = analysis_problem()
    prob, R = InverseProblem(H, y), 8e-4 * I
    rules = (LCurve(), GCV(), BayesEstimator(), UPRE(), Discrepancy(), UCurve(), Reginska(), SCurve(4.0), BayesianLCurve(),
             BayesianLCurve(criterion = MaximumCurvature()), BayesianLCurve(criterion = MinimumSpeed()), BayesianLCurve(criterion = MaximumAngularSpeed()))
    # Tikhonov: same parameters as solve, residual and solution norms
    pa = parameter_analysis(prob; rules, R)
    @test issorted(pa.λ) && pa.solution === nothing && length(pa.rules) == length(rules)
    for (rule, r) in zip(rules, pa.rules)
        s = with_logger(() -> solve(prob, Additive(Lq(2.0); λ = rule); R), NullLogger())
        @test r.λ ≈ s.λ rtol = 1e-6
        @test r.misfit ≈ sum(abs2, y - H * s.u) / 8e-4 rtol = 1e-6
        @test r.seminorm ≈ sum(abs2, s.u) rtol = 1e-6
        # the selected parameter is an optimum of the curve, or its intersection with the target
        near = findall(λ -> r.λ / 3 < λ < 3r.λ, pa.λ)
        if r.target !== nothing
            @test extrema(r.values[near])[1] <= r.target <= extrema(r.values[near])[2]
        elseif r.bound          # search interval of `solve`: the optimum of the curve can lie outside
            @test r.λ ≈ minimum(svdvals(H))^2 / 8e-4 || r.λ ≈ maximum(svdvals(H))^2 / 8e-4
        elseif r.found
            best = SourceEstimation.maximized(rule) ? argmax : argmin
            @test abs(log(pa.λ[near[best(r.values[near])]] / r.λ)) <= 1.01 * log(pa.λ[2] / pa.λ[1])
        end
    end
    @test pa.rules[2].bound && !pa.rules[6].bound            # GCV, U-curve
    # non-quadratic term: criterion at the last iteration, whose optimum is the parameter of the solution
    for rule in (GCV(), LCurve(), Discrepancy(), SCurve(2.5)), f in (Additive(Lq(1.0); λ = rule),)
        s = solve(prob, f; R, trace = true)
        s.converged || continue
        pa = parameter_analysis(prob, s; rules = rule, R)
        @test pa.solution.λ ≈ s.λ
        @test only(pa.rules).λ ≈ s.λ rtol = 1e-4
        @test pa.solution.misfit ≈ s.trace.misfit[end] rtol = 1e-6
    end
    # several parameters: common factor, 1 for the solution
    for f in (Multiplicative(ANALYSIS_LQ_GROUPS; multiparameter = true), Bayesian(ARD()))
        s = solve(prob, f; R, trace = true)
        pa = parameter_analysis(prob, s; R)
        @test pa.solution.λ == 1
        @test pa.solution.misfit ≈ s.trace.misfit[end] rtol = 1e-6
    end
    # smoothing operator, grid, samples
    @test parameter_analysis(prob; prior = Lq(2.0; L = diff_operator(12, 1)), rules = GCV()).rules[1].λ ≈ solve(prob, Additive(Lq(2.0; L = diff_operator(12, 1)); λ = GCV())).λ rtol = 1e-6
    pa = parameter_analysis(prob; npoints = 50, λrange = (1e-3, 1.0))
    @test length(pa.λ) == 50 && pa.λ[1] ≈ 1e-3 && pa.λ[end] ≈ 1
    pf = InverseProblem([H, 2H], [y y])
    @test parameter_analysis(pf; rules = GCV(), sample = 1).rules[1].λ ≈ parameter_analysis(prob; rules = GCV()).rules[1].λ
    @test parameter_analysis(pf; rules = GCV()).rules[1].λ > 0
    # arguments
    @test_throws ArgumentError parameter_analysis(prob; rules = UPRE())
    @test_throws ArgumentError parameter_analysis(prob; rules = Heuristic())
    @test_throws ArgumentError parameter_analysis(prob; λrange = (1.0, 0.1))
    @test_throws ArgumentError parameter_analysis(prob; sample = 1)
    @test_throws ArgumentError parameter_analysis(InverseProblem(sparse(H), y))
    @test SourceEstimation.rule_name(BayesianLCurve(criterion = MinimumSpeed())) == "BayesianLCurve (MinimumSpeed)"
end

@testset "Prior distribution at the solution" begin
    IP = SourceEstimation
    # normalization of the densities: line (real data), plane (complex data)
    r = exp10.(range(-14, 4; length = 200_001))
    integrate(f) = sum((f[2:end] .+ f[1:end-1]) .* diff(r)) / 2
    for q in (0.5, 1.0, 1.7, 2.0), τ in (0.3, 20.0)
        @test 2 * integrate(IP.prior_density.(Ref(IP.RealField()), r, τ, q)) ≈ 1 rtol = 1e-4
        @test integrate(2π .* r .* IP.prior_density.(Ref(IP.ComplexField()), r, τ, q)) ≈ 1 rtol = 1e-4
    end
    @test IP.prior_density(IP.RealField(), 0.3, 4.0, 2.0) ≈ sqrt(4 / 2π) * exp(-2 * 0.09)
    @test IP.prior_density(IP.ComplexField(), 0.3, 4.0, 2.0) ≈ 4 / π * exp(-4 * 0.09)
    # the log-density of the equivalent Gaussian law is tangent to that of the prior at the solution
    slope(F, v, τ, q) = (h = 1e-6v; (log(IP.prior_density(F, v + h, τ, q)) - log(IP.prior_density(F, v - h, τ, q))) / 2h)
    for T in (Float64, ComplexF64), f in (Bayesian(ANALYSIS_LQ_GROUPS), Multiplicative(Lq(0.5)), Additive(Lq(1.0); λ = GCV()), Additive(Lq(2.0); λ = GCV()))
        H, y = analysis_problem(; T)
        s = with_logger(() -> solve(InverseProblem(H, y), f), NullLogger())
        pa = prior_analysis(s)
        F = IP.field(T)
        @test pa.v ≈ s.u && pa.τs ≈ s.hyper.τs
        for (g, rows) in enumerate(pa.rows)
            i = rows[argmax(abs.(pa.v[rows]))]
            a = abs(pa.v[i])
            @test slope(F, a, 1 / pa.std[i]^2, 2.0) ≈ slope(F, a, pa.τs[g], pa.q[g]) rtol = 1e-3
        end
    end
    # smoothing operator, ARD, samples
    H, y = analysis_problem()
    prob = InverseProblem(H, y)
    s = solve(prob, Bayesian(ANALYSIS_GROUPS))
    pa = prior_analysis(s)
    @test pa.v[pa.rows[2]] ≈ diff_operator(6, 1; npts = 2) * s.u[7:12]
    s = solve(prob, Bayesian(ARD()))
    @test all(isnan, prior_analysis(s).q) && prior_analysis(s).std ≈ 1 ./ sqrt.(vec(s.hyper.τs))
    @test_throws ArgumentError prior_analysis(s; sample = 1)
    Hs, Y = [H, 2H], [y y]
    pf = InverseProblem(Hs, Y)
    s = solve(pf, Bayesian(Lq(1.0)))
    s2 = solve(InverseProblem(2H, y), Bayesian(Lq(1.0)))
    @test prior_analysis(s; sample = 2).std ≈ prior_analysis(s2).std
    @test prior_analysis(s; sample = 2).τs ≈ s2.hyper.τs
    @test_throws ArgumentError prior_analysis(s)
    s = solve(pf, Multiplicative(Lpq(2, 1)))
    @test prior_analysis(s; sample = 2).v ≈ s.u[:, 2] && isnan(only(prior_analysis(s; sample = 2).q))
    @test_throws ArgumentError prior_analysis(s)
    @test_throws ArgumentError prior_analysis(s; sample = 3)
end

@testset "Precision of the equivalent Gaussian prior" begin
    σ2 = 4e-4
    quiet(g) = with_logger(g, NullLogger())
    # posterior precision = contribution of the data + prior precision
    for T in (Float64, ComplexF64), f in (TRACED..., Bayesian(ANALYSIS_LQ_GROUPS))
        H, y = analysis_problem(; T)
        s = quiet(() -> solve(InverseProblem(H, y), f; R = σ2 * I, precision = true))
        Q = prior_precision(s)
        @test s.precision ≈ s.hyper.τn .* H' * H ./ σ2 .+ Q rtol = 1e-8
        @test Q isa (s.weights.reg.L isa SourceEstimation.IdentitySmoothing ? Diagonal : Hermitian)
        f.prior isa ARD && @test diag(Q) ≈ vec(s.hyper.τs)
    end
    # samples: independent, coupled, assembled
    Hs = [analysis_problem(seed = j)[1] for j in 1:3]
    Y = reduce(hcat, [analysis_problem(seed = j)[2] for j in 1:3])
    prob = InverseProblem(Hs, Y)
    for prior in (Lq(1.0), Lpq(2, 1))
        s = quiet(() -> solve(prob, Multiplicative(prior); precision = true))
        for j in 1:3
            @test s.precision[j] ≈ s.hyper.τn[prior isa Lq ? j : 1] .* Hs[j]' * Hs[j] .+ prior_precision(s; sample = j) rtol = 1e-8
        end
        @test_throws ArgumentError prior_precision(s)
        @test_throws ArgumentError prior_precision(s; sample = 4)
    end
    s = quiet(() -> solve(prob, Additive(Lpq(2, 1; Lc = diff_operator(3, 1; npts = 2)); λ = 0.1); precision = true))
    Q = prior_precision(s)
    @test size(Q) == (36, 36)
    @test s.precision ≈ s.hyper.τn .* cat([H' * H for H in Hs]...; dims = (1, 2)) .+ Q rtol = 1e-8
    # invalid cases
    p = InverseProblem(Hs[1], Y[:, 1])
    @test_throws ArgumentError prior_precision(solve(p, Multiplicative(Lq(1.0))); sample = 1)
    sg = quiet(() -> solve(p, Bayesian(Lq(2.0); q = Fixed()), Gibbs(nsamples = 20, burnin = 5, nchains = 1, rng = Xoshiro(1))))
    @test_throws "no weights" prior_precision(sg)
    s = quiet(() -> solve(p, Multiplicative(Lq(1.0; L = diff_operator(12, 1)))))
    s.weights.W[1] = Inf
    @test_throws "infinite weights" prior_precision(s)
end

@testset "Convention of the regularization parameter: λ = τs/τn, prior precision τs W" begin
    quiet(g) = with_logger(g, NullLogger())
    for T in (Float64, ComplexF64)
        H, y = analysis_problem(; T)
        prob = InverseProblem(H, y)
        rows = [1:6, 7:12]
        for f in (Additive(ANALYSIS_LQ_GROUPS; λ = [0.01, 0.1]), Multiplicative(ANALYSIS_LQ_GROUPS; multiparameter = true), Bayesian(ANALYSIS_LQ_GROUPS))
            s = quiet(() -> solve(prob, f))
            @test s.λ ≈ s.hyper.τs ./ s.hyper.τn
            for (g, r) in enumerate(rows)
                @test diag(prior_precision(s))[r] ≈ s.hyper.τs[g] .* s.weights.W[r]
            end
        end
        # objective of the additive formulation, ½‖r‖² + (λ/q)‖u‖_q^q (real), ‖r‖² + λ‖u‖_q^q (complex), and of the MAP with λ = τs/τn: stationary for the components whose weights are not damped
        q = 1.5
        c, φ, a = T <: Real ? (1 / 2, 1 / q, 1) : (1, 1, q / 2)
        misfit(u) = c * sum(abs2, y - H * u)
        prior(u, λ) = λ * φ * sum(x -> abs(x)^q, u)
        for (f, λ) in ((Additive(Lq(q); λ = 0.3), 0.3), (Bayesian(Lq(q); q = Fixed(), τs = 2.0, τn = 5.0), 0.4))
            s = solve(prob, f)
            @test only(s.λ) ≈ λ
            free = findall(isapprox.(vec(s.weights.W), a .* abs.(s.u) .^ (q - 2); rtol = 1e-6))
            @test length(free) >= 4
            for i in free
                d = zeros(T, 12)
                d[i] = 1e-4 * s.u[i]
                @test misfit(s.u + d) - misfit(s.u - d) ≈ prior(s.u - d, λ) - prior(s.u + d, λ) rtol = 1e-4
            end
        end
    end
    # LASSO: ½‖y - u‖² + λ‖u‖₁ → soft threshold λ (real data; the smallest component is damped)
    y = [2.0, -1.0, 0.7]
    @test solve(InverseProblem(Matrix(1.0I, 3, 3), y), Additive(Lq(1.0); λ = 0.3)).u[1:2] ≈ [1.7, -0.7] rtol = 1e-6
end
