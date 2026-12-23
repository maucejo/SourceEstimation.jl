# Parameter choice rules: criteria compared to direct computations, invariance, checks

const NEW_RULES = (UCurve(), Reginska(), Reginska(μ = 0.5), BayesianLCurve(),
                   BayesianLCurve(criterion = MaximumCurvature()), BayesianLCurve(criterion = MinimumSpeed()),
                   BayesianLCurve(criterion = MaximumAngularSpeed()), BayesianLCurve(prior = GammaPrior(αn = 0.1, βn = 1e-3, αs = 0.1, βs = 1e-6)),
                   BayesianLCurve(prior = InverseGammaPrior()), BayesianLCurve(prior = SquareRootPrior(τn = 400, τs = 1)))
const NOISE_RULES = (Discrepancy(), UPRE())

# Point force on a beam, noise of 5 %
function beam_problem(; ny = 18, seed = 1)
    H = beam_frf((ωn5 + ωn6) / 2; ny)
    u = zeros(ComplexF64, 25); u[9] = 1
    σ2 = sum(abs2, H * u) / ny * 0.05^2
    y = H * u .+ sqrt(σ2) .* randn(Xoshiro(seed), ComplexF64, ny)
    return (; H, u, y, σ2, prob = InverseProblem(H, y))
end

direct_tikhonov(H, y, λ) = (H' * H + λ * I) \ (H' * y)

@testset "New rules: SVD and GSVD, units" begin
    IP = SourceEstimation
    for T in (Float64, ComplexF64), (ny, nu) in ((20, 12), (9, 12))
        rng = Xoshiro(3)
        H = randn(rng, T, ny, nu) * Diagonal(exp10.(range(0, -2; length = nu)))
        y = H * randn(rng, T, nu) .+ 0.01 .* randn(rng, T, ny)
        W = rand(rng, nu, 1) .+ 0.5
        for rule in (NEW_RULES..., Discrepancy(), UPRE(), IP.SeminormTarget(1.0))
            sel(H, y, L; rule = rule) = IP.select_parameter(rule, IP.linear_cache(InverseProblem(H, y)), L, W)
            r = rule isa Union{Discrepancy,UPRE} ? IP.normalized_parameter(rule, IP.Normalization(1.0, 100.0)) : rule   # σ² = 1e-4
            λ1 = sel(H, y, IP.IdentitySmoothing(); rule = r)
            @test λ1 > 0
            @test sel(H, y, IP.MatrixSmoothing(sparse(1.0I, nu, nu)); rule = r) ≈ λ1 rtol = 1e-5
            r isa Union{Discrepancy,UPRE,IP.SeminormTarget} && continue
            @test sel(1e3 .* H, y, IP.IdentitySmoothing()) ≈ 1e6 * λ1 rtol = 1e-5
            @test sel(H, 1e3 .* y, IP.IdentitySmoothing()) ≈ λ1 rtol = 1e-5
        end
    end
end

@testset "Discrepancy principle (Bauer & Lukas 2011)" begin
    (; H, y, σ2, prob) = beam_problem()
    m = length(y)
    for q in (2.0, 1.0), τ in (1.0, 1.2)
        s = solve(prob, Additive(Lq(q); λ = Discrepancy(; τ)); R = σ2 * I)
        @test s.converged && s.hyper.rule_satisfied
        @test sum(abs2, y - H * s.u) ≈ τ^2 * m * σ2 rtol = 1e-5
    end
    # noise variance too small for an over-determined problem, data below the noise level
    H, y = randn(Xoshiro(1), 20, 5), randn(Xoshiro(2), 20)
    p = InverseProblem(H, y)
    for R in (1e-6I, 1e6I)
        s = @test_logs (:warn, r"`Discrepancy` has no solution") match_mode = :any solve(p, Additive(Lq(2.0); λ = Discrepancy()); R)
        @test !s.hyper.rule_satisfied
    end
    @test_throws ArgumentError Discrepancy(τ = 0)
end

@testset "UPRE (Lin & Wohlberg 2008)" begin
    IP = SourceEstimation
    rng = Xoshiro(5)
    for (ny, nu) in ((20, 12), (9, 12))
        H = randn(rng, ny, nu) * Diagonal(exp10.(range(0, -2; length = nu)))
        ut = randn(rng, nu)
        L = Matrix(diff_operator(nu, 1))
        σ2 = 1e-3
        y = H * ut .+ sqrt(σ2) .* randn(rng, ny)
        for S in (IP.IdentitySmoothing(), IP.MatrixSmoothing(sparse(L)))
            Lm = S isa IP.IdentitySmoothing ? Matrix(1.0I, nu, nu) : L
            s = IP.spectrum(IP.linear_cache(InverseProblem(H, y)), S, ones(size(Lm, 1), 1))
            @test s.nreg == rank(Lm)
            for λ in (1e-3, 0.1)
                A = H * ((H' * H + λ * Lm' * Lm) \ H')
                @test IP.upre_functional(s, λ, ny, σ2) ≈ (sum(abs2, y - A * y) + 2σ2 * tr(A)) / ny - σ2 rtol = 1e-6
            end
        end
        # unbiased estimate of the predictive risk
        λ = 0.01
        A = H * ((H' * H + λ * I) \ H')
        est, risk = 0.0, 0.0
        n = 20_000
        for _ in 1:n
            y = H * ut .+ sqrt(σ2) .* randn(rng, ny)
            est += ((sum(abs2, y - A * y) + 2σ2 * tr(A)) / ny - σ2) / n
            risk += sum(abs2, A * y - H * ut) / ny / n
        end
        @test est ≈ risk rtol = 0.05
    end
end

@testset "Regińska, U-curve and Bayesian L-curve: optimality" begin
    IP = SourceEstimation
    (; H, y, prob) = beam_problem(ny = 30)
    γ1 = opnorm(H)
    norms(λ) = (u = direct_tikhonov(H, y, λ); (sum(abs2, y - H * u), sum(abs2, u)))
    for μ in (0.5, 1.0)
        λ = solve(prob, Additive(Lq(2.0); λ = Reginska(μ = μ))).λ
        ρ, ξ = norms(λ)
        @test λ ≈ μ * ρ / ξ rtol = 1e-6
    end
    λ = solve(prob, Additive(Lq(2.0); λ = UCurve())).λ
    ρ, ξ = norms(λ)
    @test ρ ≈ γ1 * sqrt(λ) * ξ rtol = 1e-6
    @test solve(prob, Additive(Lq(2.0); λ = BayesianLCurve())).λ ≈ solve(prob, Additive(Lq(2.0); λ = Reginska(μ = 25 / 30))).λ rtol = 1e-8
    # generalized Gaussian prior (Eq. (74)): λ = 2K/(qm) ρ/‖u‖_q^q
    s = solve(prob, Additive(Lq(1.0); λ = BayesianLCurve()))
    @test s.converged
    ε = IP.damping(solve(prob, Additive(Lq(2.0); λ = BayesianLCurve())).u)          # damping of the weights
    @test s.λ ≈ 2 * 25 / 30 * sum(abs2, y - H * s.u) / sum(x -> abs2(x) / max(ε, abs(x)), s.u) rtol = 1e-5
    # no interior minimum (under-determined problem): L-curve, with a warning
    p = beam_problem(ny = 18).prob
    f = Additive(Lq(2.0); λ = Reginska())
    s = @test_logs (:warn, r"`Reginska` has no solution") match_mode = :any solve(p, f)
    @test !s.hyper.rule_satisfied && s.λ == solve(p, Additive(Lq(2.0))).λ
    @test_throws ArgumentError Reginska(μ = -1)
end

@testset "Bayesian L-curve: branches, derivatives and criteria (Antoni et al. 2023)" begin
    IP = SourceEstimation
    besselk_ref(ν, z) = (h = 1e-3; h * sum(t -> exp(-z * cosh(t)) * cosh(ν * t), h:h:30) + h * exp(-z) / 2)
    for (ν, z) in ((0.5, 1.0), (3.3, 0.2), (12.0, 5.0), (-2.4, 1.0))
        @test IP.log_besselk(ν, z) ≈ log(besselk_ref(ν, z)) rtol = 1e-8
    end
    @test isfinite(IP.log_besselk(500.3, 1e-8))
    priors = (GammaPrior(), GammaPrior(αn = 0.1, βn = 1e-2, αs = 0.3, βs = 1e-3), InverseGammaPrior(αn = 1, βn = 0.1, αs = 2, βs = 0.2), SquareRootPrior(τn = 100, τs = 2))
    s = (γ = [2.0, 0.7, 0.2, 0.05, 0.01], β2 = [1.0, 0.3, 0.02, 1e-3, 1e-3], δ0 = 1e-3, nfree = 0, nreg = 6, factor = 0.5)
    m, h = 7, 1e-3
    for p in priors, λ in (1e-4, 2.5e-3, 0.09, 1.0)
        c(t) = IP.bayesian_lcurve(p, s, exp(t), m)
        t = log(λ)
        c0, cp, cm = c(t), c(t + h), c(t - h)
        @test c0.dζ ≈ (cp.ζ - cm.ζ) / 2h rtol = 1e-4
        @test c0.dη ≈ (cp.η - cm.η) / 2h rtol = 1e-4
        @test c0.d2ζ ≈ (cp.ζ - 2c0.ζ + cm.ζ) / h^2 rtol = 1e-3 atol = 1e-5
        @test c0.d2η ≈ (cp.η - 2c0.η + cm.η) / h^2 rtol = 1e-3 atol = 1e-5
    end
    # Φ(x; n) = ∫ τⁿ e^(-τx) p(τ) dτ for the inverse Gamma hyperprior, up to a constant
    Φ(x, n, α, β) = (h = 1e-3; h * sum(l -> (τ = exp(l); τ^(n - α) * exp(-β / τ - x * τ)), -20:h:12))
    b(x) = IP.branch(InverseGammaPrior(), 1.5, 0.3, x, 4.0).value
    @test b(2.0) - b(0.5) ≈ log(Φ(0.5, 4.0, 1.5, 0.3)) - log(Φ(2.0, 4.0, 1.5, 0.3)) rtol = 1e-6
    # square-root L-curve: inverse Gamma laws of shape n + 1/2 and rate n τ
    b1(x) = IP.branch(InverseGammaPrior(), 3.5, 3 * 5.0, x, 3.0).value
    b2(x) = IP.branch(SquareRootPrior(τn = 1, τs = 1), 5.0, x, 3.0).value
    @test b1(2.0) - b1(0.5) ≈ b2(2.0) - b2(0.5) rtol = 1e-10
    # Jeffreys hyperprior and m = K: homothety of the L-curve in log-log scale
    s7 = merge(s, (nreg = m,))
    @test IP.select_parameter(BayesianLCurve(criterion = MaximumCurvature()), s7, m) ≈ IP.select_parameter(LCurve(), s7, m) rtol = 1e-4
    @test IP.select_parameter(BayesianLCurve(), s7, m) ≈ IP.select_parameter(Reginska(), s7, m) rtol = 1e-8
    # flat inverse Gamma hyperpriors ≈ Jeffreys; criteria at an interior stationary point
    @test IP.select_parameter(BayesianLCurve(prior = InverseGammaPrior(αn = 1e-6, βn = 1e-14, αs = 1e-6, βs = 1e-14)), s, m) ≈ IP.select_parameter(BayesianLCurve(), s, m) rtol = 1e-3
    for crit in (MarginalMAP(), MinimumSpeed(), MaximumCurvature(), MaximumAngularSpeed()), p in priors
        rule = BayesianLCurve(criterion = crit, prior = p)
        λ = @inferred IP.select_parameter(rule, s, m)
        found = rule isa IP.InteriorRule ? last(@inferred IP.find_parameter(rule, s, m)) : minimum(s.γ)^2 < λ < maximum(s.γ)^2 / 1.05
        J = IP.criterion(rule, s, m)
        found && @test J(log10(λ)) <= min(J(log10(λ) - 0.01), J(log10(λ) + 0.01))
    end
    @test_throws ArgumentError GammaPrior(βn = -1)
    @test_throws ArgumentError InverseGammaPrior(βn = 0)
    @test_throws ArgumentError SquareRootPrior(τn = 0, τs = 1)
end

@testset "S-curve" begin
    (; H, y, prob) = beam_problem()
    s = solve(prob, Additive(Lq(2.0); λ = SCurve(0.05)))
    @test sum(abs2, s.u) ≈ 0.05 rtol = 1e-8
    s = solve(prob, Additive(Lq(1.0); λ = SCurve(0.9)))
    @test s.converged && s.hyper.rule_satisfied
    @test norm(s.u, 1) ≈ 0.9 rtol = 1e-6
    @test argmax(abs.(s.u)) == 9
    s = @test_logs (:warn, r"`SCurve` has no solution") match_mode = :any solve(InverseProblem(randn(Xoshiro(1), 8, 3), ones(8)), Additive(Lq(2.0); λ = SCurve(1e6)))
    @test !s.hyper.rule_satisfied
    @test_throws ArgumentError solve(prob, Multiplicative(Lq(1.0)); init = SCurve(1.0))
    # groups with different exponents: sum of the terms
    s = solve(prob, Additive(Groups(1:12 => Lq(1.0), 13:25 => Lq(2.0)); λ = SCurve(0.8)))
    @test norm(s.u[1:12], 1) + sum(abs2, s.u[13:25]) ≈ 0.8 rtol = 1e-6
    @test_throws ArgumentError SCurve(0)
end

@testset "New rules: solve" begin
    (; H, u, y, σ2, prob) = beam_problem(ny = 30)
    for rule in (NEW_RULES..., NOISE_RULES...)
        s = solve(prob, Additive(Lq(1.0); λ = rule); R = σ2 * I)
        @test argmax(abs.(s.u)) == 9
        @test relative_error(u, s; p = 2) < 100
    end
    # noise level required, including for an initialization; R = I is a noise level
    for rule in NOISE_RULES
        @test_throws ArgumentError solve(prob, Additive(Lq(2.0); λ = rule))
        @test_throws ArgumentError solve(prob, Multiplicative(Lq(1.0)); init = rule)
        @test_throws ArgumentError solve(prob, Bayesian(Lq(1.0)), Gibbs(); init = Additive(Lq(2.0); λ = rule))
        a = solve(prob, Additive(Lq(2.0); λ = rule); R = σ2 * I)
        w = InverseProblem(H ./ sqrt(σ2), y ./ sqrt(σ2))
        @test solve(w, Additive(Lq(2.0); λ = rule); R = I).u ≈ a.u rtol = 1e-6
    end
    # space–frequency: one parameter per frequency, or a common one
    Hs = [beam_frf(ω) for ω in (3000.0, 9000.0, 14000.0)]
    Y = reduce(hcat, [H * u for H in Hs])
    v = vec(sum(abs2, Y; dims = 1)) ./ 30 .* 0.05^2
    Y .+= sqrt.(v') .* randn(Xoshiro(2), ComplexF64, size(Y))
    p, R = InverseProblem(Hs, Y), repeat(v', 30)
    s = solve(p, Additive(Lq(2.0); λ = Discrepancy()); R)
    @test length(s.λ) == 3 && s.hyper.rule_satisfied == [true, true, true]
    r2 = [sum(abs2, Y[:, j] - Hs[j] * s.u[:, j]) / v[j] for j in 1:3]
    @test r2 ≈ fill(30, 3) rtol = 1e-6
    s = solve(p, Additive(Lpq(2, 1); λ = Discrepancy()); R)
    @test sum(sum(abs2, Y[:, j] - Hs[j] * s.u[:, j]) / v[j] for j in 1:3) ≈ 90 rtol = 1e-5
    @test_throws ArgumentError solve(InverseProblem(sparse(H), y), Additive(Lq(2.0); λ = Reginska()))
end

@testset "Noise rules as initialization of the Bayesian solvers" begin
    # normalized units: the starting point is the one obtained in the original units
    IP = SourceEstimation
    (; H, y, σ2) = beam_problem(ny = 30)
    c = IP.linear_cache(InverseProblem(H, y), σ2 * I)
    n = IP.normalization(c, Estimated())
    cn, W = IP.normalize_cache(c, n), ones(25, 1)
    for rule in NOISE_RULES
        λ = IP.select_parameter(rule, c, IP.IdentitySmoothing(), W)
        λn = IP.select_parameter(IP.normalized_parameter(rule, n), cn, IP.IdentitySmoothing(), W)
        @test λn ≈ IP.normalized_parameter(λ, n) rtol = 1e-6
        for prior in (Lq(1.0), ARD())
            @test solve(InverseProblem(H, y), Bayesian(prior); R = σ2 * I, init = rule).converged
        end
    end
end
