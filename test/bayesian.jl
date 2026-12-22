@testset "Bayesian, real data" begin
    Random.seed!(4)
    H = real(beam_frf((ωn5 + ωn6) / 2))
    u = zeros(25)
    u[9] = 1
    y0 = H * u
    σ = 0.02norm(y0) / sqrt(length(y0))
    s = solve(InverseProblem(H, y0 .+ σ .* randn(length(y0))), Bayesian(Lq(1.0)))
    @test eltype(s.u) <: Real
    @test argmax(abs.(s.u)) == 9
    @test norm(s.u - u) / norm(u) < 0.1
    # real model: τn estimates 1/σ²
    @test 0.1 < s.hyper.τn * σ^2 < 3
    # λ_g = τs_g / τn (MAP ½‖r‖² + (λ/q)‖u‖_q^q in the real case)
    @test s.λ ≈ s.hyper.τs ./ s.hyper.τn
end

@testset "Generalized Gaussian priors (real / complex)" begin
    IP = SourceEstimation
    # real prior ∝ exp(-(τs/q)|v|^q), complex prior ∝ exp(-τs|v|^q): the alternating
    # estimation of (q, τs) recovers the parameters of the sampled distribution
    Random.seed!(8)
    n, τ = 20_000, 4.0
    cases = [(IP.RealField(), 2.0, randn(n) / sqrt(τ)),                          # N(0, 1/τ)
             (IP.RealField(), 1.0, (2 .* rand(Bool, n) .- 1) .* randexp(n) ./ τ),  # Laplace
             (IP.ComplexField(), 2.0, randn(ComplexF64, n) / sqrt(τ))]            # CN(0, 1/τ)
    for (F, qtrue, v) in cases
        q, τs = 1.0, 1.0
        for _ in 1:50
            q = IP.optimal_shape(F, v, τs, (0.05, 2.0))
            τs = IP.signal_precision(F, v, q)
        end
        @test q ≈ qtrue rtol = 0.05
        @test τs ≈ τ rtol = 0.1
    end
end

@testset "Element-wise Bayesian (RVR)" begin
    # reference: direct port of the original RVR implementation, with the rate β of the hyperprior equal to that of the package, given in normalized units (1/(|v|² + 2b) for real data, 1/(|v|² + b) for complex data)
    IP = SourceEstimation
    rate(H, y) = (eltype(H) <: Real ? 2 : 1) * IP.HYPER_B * IP.normalization(IP.linear_cache(InverseProblem(H, y)), Estimated()).u^2
    function rvr_ref(A, b, λ0, β = rate(A, b))
        α, tol, maxit = 1.0, 1e-8, 200
        Atb, AtA = A'b, A'A
        X0 = (AtA + λ0 * I) \ Atb
        X, Λ = copy(X0), Diagonal(zeros(size(A, 2)))
        crit, ee = 1.0, 0
        while crit > tol && ee <= maxit
            Λ = Diagonal(α ./ (β .+ abs2.(X0)))
            X = (AtA + Λ) \ Atb
            crit = norm(X - X0, 1) / norm(X0, 1)
            ee += 1
            X0 = X
        end
        return X, solve_identity(AtA + Λ)
    end
    Random.seed!(9)
    for T in (Float64, ComplexF64), (ny, nu) in ((30, 20), (15, 25))
        σ = 0.05
        u = zeros(T, nu); u[[4, 13]] .= (1, -2)
        # dense operator, R = σ² I (τn = 1)
        H = randn(T, ny, nu)
        y = H * u + σ * randn(T, ny)
        # same starting point as the original, ‖2 Hᴴ y‖∞: the model has several local modes
        λ0 = norm(2 * (H' * y) / σ^2, Inf)
        s = solve(InverseProblem(H, y), Bayesian(ARD()); R = σ^2 * I, precision = true, init = λ0)
        Xr, Pr = rvr_ref(H / σ, y / σ, λ0)
        @test s.u ≈ Xr rtol = 1e-6
        @test posterior_covariance(s) ≈ Pr rtol = 1e-6
        @test s.hyper.τn == 1
        # block-diagonal operator: one RVR per frequency
        Hs = [randn(T, ny, nu) for _ in 1:3]
        Y = reduce(hcat, [Hj * u + σ * randn(T, ny) for Hj in Hs])
        s = solve(InverseProblem(Hs, Y), Bayesian(ARD()); R = σ^2 * I, precision = true, init = λ0)
        for j in 1:3
            Xr, Pr = rvr_ref(Hs[j] / σ, Y[:, j] / σ, λ0)
            @test s.u[:, j] ≈ Xr rtol = 1e-5
            @test posterior_covariance(s)[j] ≈ Pr rtol = 1e-5
        end
    end
    # the ARD prior selects the element-wise algorithm and is only valid in the Bayesian formulation
    IP = SourceEstimation
    @test IP.default_algorithm(Bayesian(ARD())) isa IP.ElementWise
    fg = Bayesian(Groups(1:5 => ARD(), 6:12 => ARD(L = diff_operator(7, 1))))
    @test IP.default_algorithm(fg) isa IP.ElementWise
    Hg = randn(20, 12); ug = zeros(12); ug[3] = 1; ug[6:12] .= 0.5   # sparse, then constant
    sg = solve(InverseProblem(Hg, Hg * ug + 0.01randn(20)), fg; R = 1e-4I)
    @test sg.converged && size(sg.λ, 1) == 5 + size(diff_operator(7, 1), 1)
    @test sg.u ≈ ug rtol = 0.02
    @test IP.default_algorithm(Bayesian(Lq(2.0))) isa MAP
    @test IP.sample_coupling(ARD()) isa IP.IndependentSamples
    @test_throws ArgumentError Bayesian(ARD(); τs = 1.0)
    @test_throws ArgumentError Bayesian(Groups(1:2 => ARD(), 3:4 => Lq(1.0)))
    @test_throws ArgumentError Additive(ARD())
    @test_throws ArgumentError Multiplicative(Groups(1:2 => ARD(), 3:4 => Lq(1.0)))
    @test_throws ArgumentError solve(InverseProblem(randn(5, 4), randn(5)), Bayesian(ARD()), MAP())
    @test_throws ArgumentError solve(InverseProblem(randn(5, 4), randn(5)), Bayesian(Lq(2.0)), IP.ElementWise())
    # ARD with L ≠ I on pure noise: Lᴴ D L with weights up to 1e18 is numerically indefinite, the Cholesky factorization falls back to Bunch–Kaufman / LU (iterations go on), but the posterior quantities are not available
    Random.seed!(15)
    Hn, yn = randn(20, 12), randn(20)
    fn = Bayesian(ARD(L = diff_operator(12, 1)))
    @test all(isfinite, solve(InverseProblem(Hn, yn), fn).u)
    @test_throws ErrorException IP.posterior_cholesky([1.0 2.0; 2.0 1.0])
    # fallback chain of the dense solves
    A = [1.0 2.0; 2.0 1.0]                                   # symmetric indefinite
    x = [1.0, 0.0]
    z = copy(x)
    @test !IP.hermitian_ldiv!(copy(A), z, B -> copyto!(B, A))    # solved, but not by Cholesky
    @test z ≈ A \ x
    @test_throws ErrorException IP.hermitian_ldiv!(zeros(2, 2), copy(x), B -> fill!(B, 0))
end

@testset "Bayesian hyperparameters and credible intervals" begin
    @test_throws ArgumentError Bayesian(Lq(1.0); τn = -1.0)
    @test_throws ArgumentError Bayesian(Lq(1.0); τn = [1.0])
    # Gaussian prior with fixed exact hyperparameters: exact Gaussian posterior
    #   real:    u ~ N(0, 1)  ⇔ exp(-τs u²/2) with τs = 1 ; noise N(0, σ²), τn = 1
    #   complex: u ~ CN(0, 1) ⇔ exp(-τs |u|²) with τs = 1  ; noise CN(0, σ²), τn = 1
    Random.seed!(7)
    n, m, σ = 10, 30, 0.5
    for (T, τs) in ((Float64, 1.0), (ComplexF64, 1.0))
        H = randn(T, m, n)
        reg = Bayesian(Lq(2.0); τn = 1.0, τs = τs, q = Fixed())
        Σexact = solve_identity(H'H / σ^2 + I)
        covered, total = 0, 0
        for _ in 1:200
            u = randn(T, n)
            y = H * u + σ * randn(T, m)
            s = solve(InverseProblem(H, y), reg; R = σ^2 * I, precision = true)
            @test s.u ≈ Σexact * (H'y) / σ^2
            @test posterior_covariance(s) ≈ Σexact
            lo, up = credible_interval(s; level = 0.95, nsamples = 4000)
            if T <: Real
                covered += count(lo .<= u .<= up); total += n
            else
                covered += count(real(lo) .<= real(u) .<= real(up)) +
                           count(imag(lo) .<= imag(u) .<= imag(up))
                total += 2n
            end
        end
        @test 0.93 < covered / total < 0.97
        # samples u = μ + S z, Σ = S Sᴴ: empirical mean and covariance
        y = H * randn(T, n) + σ * randn(T, m)
        s = solve(InverseProblem(H, y), reg; R = σ^2 * I, precision = true)
        X = posterior_samples(s, 100_000; rng = Xoshiro(1))
        @test size(X) == (n, 100_000)
        @test isapprox(vec(sum(X; dims = 2)) / 100_000, s.u; atol = 0.02)
        Xc = X .- s.u
        @test isapprox(Xc * Xc' / 100_000, Σexact; atol = 0.02)
    end
    # estimated vs fixed hyperparameters
    Random.seed!(1)
    H = beam_frf((ωn5 + ωn6) / 2)
    u = zeros(ComplexF64, size(H, 2)); u[17] = 1
    y0 = H * u
    y = y0 .+ 0.05norm(y0) / sqrt(length(y0)) .* randn(ComplexF64, length(y0))
    prob = InverseProblem(H, y)
    se = solve(prob, Bayesian(Lq(1.0)))
    sf = solve(prob, Bayesian(Lq(1.0); τn = se.hyper.τn, q = Fixed()))
    @test sf.hyper.τn == se.hyper.τn
    # default τn: estimated without R, 1 (exact covariance) when R is given
    σ2 = (0.05norm(y0))^2 / length(y0)
    @test se.hyper.τn != 1
    @test solve(prob, Bayesian(Lq(1.0)); R = σ2 * I).hyper.τn == 1
    @test solve(prob, Bayesian(Lq(1.0); τn = Estimated()); R = σ2 * I).hyper.τn != 1
    @test sf.hyper.q == [1.0]
    @test sf.λ ≈ sf.hyper.τs ./ sf.hyper.τn          # complex: ‖r‖² + λ‖u‖_q^q
    @test argmax(abs.(sf.u)) == 17
end
