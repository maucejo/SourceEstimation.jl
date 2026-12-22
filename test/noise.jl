@testset "Noise covariance" begin
    Random.seed!(6)
    H, y = randn(15, 10), randn(15)
    prob = InverseProblem(H, y)
    # σ²I: equivalent to a rescaled regularization parameter
    s = solve(prob, Additive(Lq(2.0); λ = 0.3); R = 4.0I)
    @test s.u ≈ (H'H + 1.2I) \ (H'y)
    # diagonal R given as a vector, a Diagonal or a full diagonal matrix
    v = rand(15) .+ 0.5
    ref = (H' * (H ./ v) + 0.3I) \ (H' * (y ./ v))
    for R in (v, Diagonal(v), Matrix(Diagonal(v)))
        @test solve(prob, Additive(Lq(2.0); λ = 0.3); R).u ≈ ref
    end
    @test_throws ArgumentError solve(prob, Additive(Lq(2.0); λ = 0.3); R = ones(15, 15))
    @test_throws DimensionMismatch solve(prob, Additive(Lq(2.0); λ = 0.3); R = ones(14))
    # posterior covariance of the additive formulation
    s = solve(prob, Additive(Lq(2.0); λ = 0.3); R = v, precision = true)
    @test posterior_covariance(s) ≈ solve_identity(H' * (H ./ v) + 0.3I)
    @test s.precision ≈ H' * (H ./ v) + 0.3I
    @test posterior_std(s) ≈ sqrt.(diag(solve_identity(H' * (H ./ v) + 0.3I)))
    @test_throws ArgumentError posterior_std(solve(prob, Additive(Lq(2.0); λ = 0.3)))
end

@testset "Full noise covariance (correlated channels)" begin
    IP = SourceEstimation
    Random.seed!(16)
    # exponentially correlated channels, real and complex (Hermitian) covariances
    corr(n, ρ) = [ρ^abs(i - j) for i in 1:n, j in 1:n]
    tikhonov(H, y, R, λ) = (H' * (R \ H) + λ * I) \ (H' * (R \ y))   # closed form with R⁻¹
    for T in (Float64, ComplexF64)
        H, y = randn(T, 15, 10), randn(T, 15)
        R = 0.5 .* corr(15, 0.7)
        T <: Complex && (R = R .+ 0.1im .* (triu(ones(15, 15), 1) .- tril(ones(15, 15), -1)) .* R)
        @test ishermitian(R) && isposdef(R)
        prob = InverseProblem(H, y)
        ref = tikhonov(H, y, R, 0.3)
        @test solve(prob, Additive(Lq(2.0); λ = 0.3); R).u ≈ ref
        @test solve(prob, Additive(Lq(2.0); λ = 0.3); R = Hermitian(R)).u ≈ ref
        # posterior precision Hᴴ R⁻¹ H + λ I, τn = 1 (R exact)
        s = solve(prob, Additive(Lq(2.0); λ = 0.3); R, precision = true)
        @test s.precision ≈ H' * (R \ H) + 0.3I
        @test solve(prob, Bayesian(Lq(1.0)); R).hyper.τn == 1
        # IR with a non-quadratic prior: same result as the problem whitened by hand (C⁻¹ H, C⁻¹ y)
        C = cholesky(Hermitian(R)).L
        @test solve(prob, Multiplicative(Lq(1.0)); R).u ≈ solve(InverseProblem(C \ H, C \ y), Multiplicative(Lq(1.0))).u
        # the whitening factor does not matter: symmetric square root
        S = sqrt(Hermitian(R))
        @test solve(prob, Multiplicative(Lq(1.0)); R).u ≈ solve(InverseProblem(S \ H, S \ y), Multiplicative(Lq(1.0))).u rtol = 1e-6
        # ill-posedness of the whitened operator
        @test ill_posedness(prob; R).σ ≈ svdvals(C \ H)
    end
    # errors: not symmetric, not positive definite, complex covariance of real data, size
    H, y = randn(15, 10), randn(15)
    prob = InverseProblem(H, y)
    A = corr(15, 0.7); A[1, 2] += 0.1
    @test_throws ArgumentError solve(prob, Additive(Lq(2.0); λ = 0.3); R = A)
    @test_throws ArgumentError solve(prob, Additive(Lq(2.0); λ = 0.3); R = corr(15, 0.7) - 2I)
    @test_throws ArgumentError solve(prob, Additive(Lq(2.0); λ = 0.3); R = ComplexF64.(corr(15, 0.7)) + 0.01im * (ones(15, 15) - I) .* sign.((1:15) .- (1:15)'))
    @test_throws DimensionMismatch solve(prob, Additive(Lq(2.0); λ = 0.3); R = corr(14, 0.7))

    # space–frequency: covariance of the measurement points, common or one per frequency
    ωs = 2π .* [40.0, 75.0, 120.0]
    Hs = [beam_frf(ω; ny = 12, nu = 8) for ω in ωs]
    U = zeros(ComplexF64, 8, 3); U[3, :] .= 1
    Y = reduce(hcat, [Hs[j] * U[:, j] for j in 1:3]) .+ 1e-3 .* randn(ComplexF64, 12, 3)
    pf = InverseProblem(Hs, Y)
    Rp = 1e-6 .* corr(12, 0.6)
    Rs = [k * 1e-6 .* corr(12, 0.3k) for k in 1:3]
    for (R, Rj) in ((Rp, j -> Rp), (Rs, j -> Rs[j]))
        # independent frequencies (per-sample strategy)
        s = solve(pf, Additive(Lq(2.0); λ = 0.3); R)
        @test s.u ≈ reduce(hcat, [tikhonov(Hs[j], Y[:, j], Rj(j), 0.3) for j in 1:3])
        # coupled frequencies, block by block (joint) and assembled (operator along the frequencies)
        whitened = InverseProblem([cholesky(Hermitian(Rj(j))).L \ Hs[j] for j in 1:3],
                                  reduce(hcat, [cholesky(Hermitian(Rj(j))).L \ Y[:, j] for j in 1:3]))
        for f in (Multiplicative(Lpq(2, 0.5)), Multiplicative(Lpq(2, 0.5; Lc = diff_operator(3, 1))))
            @test solve(pf, f; R, maxiter = 30).u ≈ solve(whitened, f; maxiter = 30).u rtol = 1e-6
        end
        # Gibbs sampler, one chain per frequency: reproducible, τn = 1
        g = with_logger(NullLogger()) do        # short chains: convergence warning
            solve(pf, Bayesian(Lq(1.0); q = Fixed()), Gibbs(nsamples = 50, burnin = 10, rng = Xoshiro(2)); R)
        end
        @test all(==(1), g.hyper.τn)
    end
    # a covariance correlating the frequencies couples the problems
    @test_throws ArgumentError solve(pf, Additive(Lq(2.0); λ = 0.3); R = 1e-6 .* corr(36, 0.5))
    @test_throws DimensionMismatch solve(pf, Additive(Lq(2.0); λ = 0.3); R = Rs[1:2])

    # space–time (dense operator acting on vec(U), data ny × nt): covariance of the points
    # common to all the time steps, or of all the data
    Hst, Yst = randn(12, 9), randn(4, 3)
    pst = InverseProblem(Hst, Yst)
    Rpt = corr(4, 0.5)
    ref = tikhonov(Hst, vec(Yst), kron(I(3), Rpt), 0.3)
    @test vec(solve(pst, Additive(Lq(2.0); λ = 0.3); R = Rpt).u) ≈ ref
    @test vec(solve(pst, Additive(Lq(2.0); λ = 0.3); R = kron(I(3), Rpt) + 0.1 * corr(12, 0.2)).u) ≈
          tikhonov(Hst, vec(Yst), kron(I(3), Rpt) + 0.1 * corr(12, 0.2), 0.3)
    # a full matrix of the size of y is read as variances, unless wrapped in Symmetric
    Ysq = randn(4, 4)
    @test IP.noise_model(fill(2.0, 4, 4), Ysq) == fill(2.0, 4, 4)
    @test IP.noise_model(Symmetric(Rpt), Ysq) isa IP.NoiseCovariance
    # sparse operator: same solution as the dense one
    @test solve(InverseProblem(sparse(Hst), vec(Yst)), Additive(Lq(2.0); λ = 0.3); R = kron(I(3), Rpt)).u ≈ ref
end
