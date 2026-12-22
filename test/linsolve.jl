@testset "Weighted solves" begin
    Random.seed!(0)
    IP = SourceEstimation
    # every regime × smoothing operator × field, against the explicit formulas
    for T in (Float64, ComplexF64), (ny, nu) in ((12, 8), (8, 8), (5, 8)), ns in (1, 3)
        Lsq = diagm(nu, nu, 0 => fill(2.0, nu), 1 => -ones(nu - 1))       # square invertible
        Lrect = diagm(nu, nu, 0 => -ones(nu), 1 => ones(nu - 1))[1:nu-1, :]   # rectangular
        for (Lop, Lm) in ((IP.IdentitySmoothing(), Matrix(1.0I, nu, nu)),
                          (IP.MatrixSmoothing(sparse(Lsq)), Lsq),
                          (IP.MatrixSmoothing(sparse(Lrect)), Lrect))
            Lg = kron(I(ns), Lm)
            # dense operator acting on vec(U) (space–time layout when ns > 1)
            H, y = randn(T, ny * ns, nu * ns), randn(T, ny, ns)
            c = IP.linear_cache(InverseProblem(H, ns == 1 ? vec(y) : y))
            @test (c isa IP.Underdetermined) == (ny < nu)
            D = rand(size(Lm, 1), ns) .+ 0.1
            A = H'H + Lg' * Diagonal(vec(D)) * Lg
            @test vec(IP.weighted_solve(c, Lop, D)) ≈ A \ (H' * vec(y))
            @test IP.inverse_apply(IP.posterior_factor(c, Lop, D), Matrix{T}(I, nu * ns, nu * ns)) ≈ solve_identity(A)
            @test IP.precision_matrix(c, Lop, D, 2.0) ≈ 2A
            # block-diagonal operator
            Hs = [randn(T, ny, nu) for _ in 1:ns]
            cb = IP.linear_cache(InverseProblem(Hs, y))
            U = IP.weighted_solve(cb, Lop, D)
            Fb = IP.posterior_factor(cb, Lop, D)
            Σ = [IP.inverse_apply(Fb[j], Matrix{T}(I, nu, nu)) for j in 1:ns]
            for j in 1:ns
                Aj = Hs[j]'Hs[j] + Lm' * Diagonal(D[:, j]) * Lm
                @test U[:, j] ≈ Aj \ (Hs[j]' * y[:, j])
                @test Σ[j] ≈ solve_identity(Aj)
            end
        end
    end
    @test IP.MatrixSmoothing(sparse([1.0 1; 1 1])) isa IP.SingularSmoothing
    @test IP.MatrixSmoothing(sparse([1.0 1; 0 1])) isa IP.InvertibleSmoothing
    # Tikhonov with a fixed parameter: closed form
    H, y = randn(15, 10), randn(15)
    s = solve(InverseProblem(H, y), Additive(Lq(2.0); λ = 0.3))
    @test s.u ≈ (H'H + 0.3I) \ (H'y)
    @test s.converged
    # ... with a smoothing operator (first-order differences, non-square)
    Dx = diagm(10, 10, 0 => -ones(10), 1 => ones(9))[1:9, :]
    s = solve(InverseProblem(H, y), Additive(Lq(2.0; L = Dx); λ = 0.3))
    @test s.u ≈ (H'H + 0.3Dx'Dx) \ (H'y)
end

@testset "Parameter choice" begin
    Random.seed!(3)
    H = randn(20, 12)
    y = H * randn(12) .+ 0.1randn(20)
    c = SourceEstimation.linear_cache(InverseProblem(H, y))
    W = rand(12, 1) .+ 0.5
    Lid = SourceEstimation.IdentitySmoothing()
    Lmat = SourceEstimation.MatrixSmoothing(sparse(1.0I, 12, 12))
    # the SVD and generalized SVD paths describe the same problem
    for rule in (LCurve(), GCV(), BayesEstimator())
        λ1 = SourceEstimation.select_parameter(rule, c, Lid, W)
        λ2 = SourceEstimation.select_parameter(rule, c, Lmat, W)
        @test λ1 > 0
        @test isapprox(λ1, λ2; rtol = 1e-6)
    end
    # 1D refinement: Brent's method, and refined grid search better than the grid alone
    x, fx = SourceEstimation.brent(x -> (x - 0.3)^2 + 1, -2, 3)
    @test x ≈ 0.3 atol = 1e-7
    @test fx ≈ 1
    @test SourceEstimation.grid_minimize(x -> (x - 0.3)^2 + 1, range(-2, 3; length = 11)) ≈ 0.3 atol = 1e-7
    sp = SourceEstimation.spectrum(c, Lid, W)
    t = sort(log10.(SourceEstimation.lambda_grid(sp.γ)))
    for rule in (LCurve(), GCV(), BayesEstimator())
        J = SourceEstimation.criterion(rule, sp, length(y))
        λ = SourceEstimation.select_parameter(rule, sp, length(y))
        @test J(log10(λ)) <= minimum(J.(t))
    end
    s = solve(InverseProblem(H, y), Additive(Lq(2.0); λ = BayesEstimator()))
    @test s.λ > 0 && s.converged
    # non-square L: the null space of L is left unregularized
    Dx = diagm(12, 12, 0 => -ones(12), 1 => ones(11))[1:11, :]
    sp = SourceEstimation.spectrum(c, SourceEstimation.MatrixSmoothing(sparse(Dx)), ones(11, 1))
    @test sp.nfree == 1 && length(sp.γ) == 11
end

@testset "Factorization reused after a solve" begin
    IP = SourceEstimation
    rng = Xoshiro(4)
    for T in (Float64, ComplexF64), (ny, nu) in ((12, 8), (6, 8)),
        S in (IP.IdentitySmoothing(), IP.MatrixSmoothing(sparse(diff_operator(8, 1))), IP.MatrixSmoothing(sparse(3.0I + randn(rng, 8, 8))))

        c = IP.linear_cache(InverseProblem(randn(rng, T, ny, nu), randn(rng, T, ny)))
        D = rand(rng, S isa IP.IdentitySmoothing ? nu : size(S.L, 1), 1) .+ 0.1
        sys = IP.linear_system(c, S)
        IP.weighted_solve!(zeros(T, nu, 1), sys, D)
        F, F0 = IP.last_factor(sys, D), IP.posterior_factor(c, S, D)
        @test IP.inverse_apply(F, Matrix{T}(I, nu, nu)) ≈ IP.inverse_apply(F0, Matrix{T}(I, nu, nu))
        # same draws as with a new factorization
        @test IP.centered_samples(Xoshiro(1), c, S, D, F, 2.0, 3) ≈ IP.centered_samples(Xoshiro(1), c, S, D, F0, 2.0, 3)
    end
end

@testset "L-curve: curvature and corner" begin
    IP = SourceEstimation
    s = (γ = [2.0, 0.7, 0.2, 0.05, 0.01], β2 = [1.0, 0.3, 0.02, 1e-3, 1e-3], δ0 = 1e-3, nfree = 0)
    # signed curvature of t = log λ ↦ (log ‖r‖, log ‖Lu‖) by central differences
    function curve(t)
        f = IP.filter_factors(s.γ, exp(t))
        return [log(sum(@. (1 - f)^2 * s.β2) + s.δ0), log(sum(@. f^2 / s.γ^2 * s.β2))] ./ 2
    end
    function curvature(t, h = 1e-3)
        d1 = (curve(t + h) - curve(t - h)) / 2h
        d2 = (curve(t + h) - 2 * curve(t) + curve(t - h)) / h^2
        return (d1[1] * d2[2] - d2[1] * d1[2]) / norm(d1)^3
    end
    for λ in (1e-4, 2.5e-3, 0.09, 1.0)
        @test IP.lcurve_curvature(s, λ) ≈ curvature(log(λ)) rtol = 1e-4
    end
    # λ ‖u‖² scales as ‖Hu‖², whatever the units
    H = beam_frf((ωn5 + ωn6) / 2; ny = 18)
    y = H[:, 9] .+ 0.05 * norm(H[:, 9]) / sqrt(18) .* randn(Xoshiro(1), ComplexF64, 18)
    λL(b) = IP.select_parameter(LCurve(), IP.linear_cache(InverseProblem(b * H, b * y)), IP.IdentitySmoothing(), ones(25, 1))
    @test λL(1e8) ≈ 1e16 * λL(1.0) rtol = 1e-3
end

@testset "Bayesian estimator: marginal posterior of λ" begin
    IP = SourceEstimation
    # reference: -log ∫ N_c(y | 0, α (λ I + H Hᴴ)) α dα, integrated numerically over log α
    function marginal(K, y, λ)
        F = cholesky(Hermitian(λ * I + K))
        N, Q = length(y), real(dot(y, F \ y))
        a = range(log(Q / N) - 6, log(Q / N) + 12; length = 5001)
        g = @. (2 - N) * a - Q * exp(-a)
        return logdet(F) - maximum(g) - log(sum(exp.(g .- maximum(g))))
    end
    rng = Xoshiro(1)
    for (ny, nu) in ((40, 12), (12, 12), (10, 25))      # over-determined: data outside the range of H
        H = randn(rng, ComplexF64, ny, nu)
        y = H * randn(rng, ComplexF64, nu) .+ 0.5 .* randn(rng, ComplexF64, ny)
        s = IP.spectrum(IP.linear_cache(InverseProblem(H, y)), IP.IdentitySmoothing(), ones(nu, 1))
        shift = [IP.bayes_functional(s, λ, ny) - marginal(H * H', y, λ) for λ in (1e-2, 0.1, 1.0, 10.0)]
        @test all(isapprox.(shift, shift[1]; atol = 1e-6))  # equal up to a constant
    end
end
