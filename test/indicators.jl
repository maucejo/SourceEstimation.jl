@testset "Performance indicators" begin
    uref = [1.0, -2.0, 0.0, 3.0]
    u = [1.0, -1.0, 0.5, 3.0]
    @test relative_error(uref, u) ≈ 100 * 1.5 / 6
    @test relative_error(uref, u; p = 2) ≈ 100 * norm(uref - u) / norm(uref)
    @test correlation(uref, -2uref) ≈ 100
    @test correlation(uref, [0.0, 0.0, 1.0, 0.0]) ≈ 0 atol = 1e-12
    @test_throws DimensionMismatch relative_error(uref, u[1:3])

    # covariances: one per sample (marginal blocks, Kalman filter) or one for all the unknowns
    Uref, U = randn(3, 4), randn(3, 4)
    Σs = [Matrix(Diagonal(fill(Float64(k), 3))) for k in 1:4]
    Σfull = cat(Σs...; dims = (1, 2))
    @test precision_metric(Σs; covariance = true) ≈ sqrt(3 * sum(1:4) / 12)
    @test precision_metric(Σfull; covariance = true) ≈ precision_metric(Σs; covariance = true)
    mse = (sum(abs2, Uref - U) + 3 * sum(1:4)) / 12
    @test accuracy_metric(Uref, U, Σs; covariance = true) ≈ sqrt(mse)
    @test accuracy_metric(Uref, U, Σfull; covariance = true) ≈ sqrt(mse)
    @test accuracy_metric(Uref, U, zeros(12, 12); covariance = true) ≈ sqrt(sum(abs2, Uref - U) / 12)
    @test_throws DimensionMismatch accuracy_metric(Uref, U, Σs[1:3]; covariance = true)

    # precisions (default): dense, Hermitian, sparse, diagonal, blocks — same values as Q⁻¹
    for T in (Float64, ComplexF64)
        B = randn(T, 12, 12)
        Q = B' * B + 12I
        Σ = solve_identity(Q)
        P = precision_metric(Σ; covariance = true)
        @test precision_metric(Q) ≈ P
        @test precision_metric(Hermitian(Q)) ≈ P
        @test precision_metric(sparse(Q)) ≈ P
        @test SourceEstimation.inverse_diagonal(sparse(Q); chunk = 5) ≈ real(diag(Σ))
        @test accuracy_metric(vec(Uref), vec(U), Q) ≈ accuracy_metric(vec(Uref), vec(U), Σ; covariance = true)
        # wrappers storing a single triangle
        @test precision_metric(Hermitian(tril(Q), :L)) ≈ P
        @test precision_metric(Hermitian(sparse(triu(Q)), :U)) ≈ P
        @test precision_metric(Hermitian(sparse(tril(Q)), :L)) ≈ P
        # one block per sample, real or complex
        Qs = [(C = randn(T, 3, 3); C' * C + 3I) for _ in 1:4]
        Σs_T = solve_identity.(Qs)
        @test precision_metric(Qs) ≈ precision_metric(Σs_T; covariance = true)
        @test precision_metric(Qs) ≈ precision_metric(cat(Qs...; dims = (1, 2)))
        Ur, Uc = randn(T, 3, 4), randn(T, 3, 4)
        @test accuracy_metric(Ur, Uc, Qs) ≈ accuracy_metric(Ur, Uc, Σs_T; covariance = true)
        @test precision_metric(Diagonal(T[4, 1])) ≈ sqrt((0.25 + 1) / 2)
    end
    @test precision_metric(Diagonal([4.0, 1.0])) ≈ sqrt((0.25 + 1) / 2)
    @test precision_metric([inv(S) for S in Σs]) ≈ precision_metric(Σs; covariance = true)

    # from a solution: variances by block solves, same values as its precision matrix
    Random.seed!(21)
    for T in (Float64, ComplexF64)
        H, y = randn(T, 12, 6), randn(T, 12)
        s = solve(InverseProblem(H, y), Additive(Lq(2.0); λ = 0.5); precision = true)
        ur = randn(T, 6)
        @test precision_metric(s) ≈ precision_metric(s.precision)
        @test precision_metric(s) ≈ precision_metric(posterior_covariance(s); covariance = true)
        @test accuracy_metric(ur, s) ≈ accuracy_metric(ur, s.u, s.precision)
        @test relative_error(ur, s) == relative_error(ur, s.u)
    end

    ind = [2.0 4.0; 1.0 8.0; 4.0 2.0]
    @test performance_ratio(ind) ≈ [sqrt(2 * 2), sqrt(1 * 4), sqrt(4 * 1)]
    @test_throws ArgumentError performance_ratio([0.0 1.0])
end

@testset "Ill-posedness indicators" begin
    rng = Xoshiro(31)
    m, n = 60, 40
    V = Matrix(qr(randn(rng, m, m)).Q)[:, 1:n]
    W = Matrix(qr(randn(rng, n, n)).Q)
    svd_operator(σ) = V * Diagonal(σ) * W'

    # polynomial decay σᵢ = i⁻², smooth field wᵢᴴ u = σᵢ: coefficients σᵢ², Picard satisfied
    σ = (1:n) .^ -2.0
    H = svd_operator(σ)
    u = W * σ
    η = 1e-4
    y = H * u + η * randn(rng, m)
    ip = ill_posedness(H, y; R = η^2 * I)
    @test ip.σ ≈ σ ./ η                                    # whitened operator H / η
    @test !ip.noise_estimated && ip.noise_level == 1
    @test ip.picard_satisfied
    @test 1.2 < ip.picard_slope < 2.5                      # ≈ 2, flattened near the noise floor
    @test 5 <= ip.picard_index <= 10                       # σᵢ² ≈ 2η up to i ≈ 8
    @test ip.decay_rate ≈ 2 atol = 1e-8
    @test ip.severity == :moderate
    @test ip.numerical_rank == n && ip.nullity == 0
    @test ip.condition_number ≈ n^2                        # invariant to the whitening
    @test ill_posedness(H, y).σ ≈ σ                        # R unknown: no whitening
    # unknown noise level: estimated from the residual outside the range of H (m > n)
    ipe = ill_posedness(H, y)
    @test ipe.noise_estimated
    @test 0.7η < ipe.noise_level < 1.4η
    @test abs(ipe.picard_index - ip.picard_index) <= 2
    @test ill_posedness(InverseProblem(H, y); R = η^2 * I).picard_index == ip.picard_index

    # rough field wᵢᴴ u = 1/σᵢ: flat exact coefficients, Picard condition violated
    y = H * (W * (1 ./ σ)) + 1e-10 * randn(rng, m)
    ipv = ill_posedness(H, y; R = 1e-20 * I)
    @test !ipv.picard_satisfied
    @test abs(ipv.picard_slope) < 0.2
    @test ipv.picard_index == n

    # exponential decay: severely ill-posed; complex data
    Hc = svd_operator(exp.(-0.5 .* (1:n))) .* cis(0.3)
    ips = ill_posedness(Hc, Hc * randn(rng, ComplexF64, n))
    @test ips.severity == :severe

    # underdetermined and rank-deficient operators
    ipu = ill_posedness(randn(rng, 10, 20), randn(rng, 10))
    @test length(ipu.σ) == 10 && ipu.numerical_rank == 10 && ipu.nullity == 10
    Hd = randn(rng, 12, 6); Hd[:, 6] .= 0
    ipd = ill_posedness(Hd, randn(rng, 12))
    @test ipd.numerical_rank == 5 && ipd.nullity == 1 && ipd.condition_number == Inf

    # space–frequency problem: one analysis per frequency, per-point noise variances
    Hs = [randn(rng, ComplexF64, 8, 5) for _ in 1:3]
    Y = randn(rng, ComplexF64, 8, 3)
    ipf = ill_posedness(InverseProblem(Hs, Y); R = fill(0.5, 8))
    @test ipf isa Vector{IllPosedness} && length(ipf) == 3
    @test ipf[2].σ ≈ svdvals(Hs[2] ./ sqrt(0.5))

    @test_throws ArgumentError ill_posedness(H, y; window = 4)
    @test sprint(show, MIME("text/plain"), ip) isa String
end
