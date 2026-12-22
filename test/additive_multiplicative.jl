@testset "Point force reconstruction (single frequency)" begin
    Random.seed!(1)
    H = beam_frf((ωn5 + ωn6) / 2)
    u = zeros(ComplexF64, size(H, 2))
    u[17] = 1
    y0 = H * u
    prob = InverseProblem(H, y0 .+ 0.05norm(y0) / sqrt(length(y0)) .* randn(ComplexF64, length(y0)))
    sparse = Groups(1:12 => Lq(1.0), 13:25 => Lq(0.5))
    cases = [
        (Additive(Lq(1.0); λ = GCV()), IR()),
        (Multiplicative(Lq(0.5)), IR()),
        (Additive(Lq(1.0); λ = BayesEstimator()), IR()),
        (Multiplicative(sparse; multiparameter = true), IR()),
        (Bayesian(Lq(1.0)), MAP()),
    ]
    for (reg, alg) in cases
        s = solve(prob, reg, alg)
        @test argmax(abs.(s.u)) == 17
        @test norm(s.u - u) / norm(u) < 0.1
    end
    s = solve(prob, Bayesian(Lq(1.0)))
    @test all(0.05 .<= s.hyper.q .<= 2)
    @test s.hyper.τn > 0
end

@testset "Space–frequency mixed norm" begin
    Random.seed!(2)
    ωs = range(300, 15000, length = 20)
    Hs = [beam_frf(ω) for ω in ωs]
    U = zeros(ComplexF64, 25, length(ωs))
    U[17, :] .= 1
    Y = reduce(hcat, [Hs[j] * U[:, j] for j in eachindex(ωs)])
    prob = InverseProblem(Hs, Y)
    s = solve(prob, Multiplicative(Lpq(2, 0.5)))
    e = vec(sum(abs2, s.u; dims = 2))
    @test argmax(e) == 17
    @test e[17] / sum(e) > 0.95
    @test size(s.u) == size(U)
    # posterior covariance: one nu × nu matrix per frequency
    s = solve(prob, Additive(Lq(2.0); λ = 1e-12); precision = true)
    @test length(s.precision) == length(ωs) && length(posterior_covariance(s)) == length(ωs)
    @test size(posterior_std(s)) == size(U)
    @test size(posterior_samples(s, 10)) == (size(U)..., 10)
    lo, up = credible_interval(s; nsamples = 500)
    @test size(lo) == size(U) && all(real(lo) .<= real(s.u) .<= real(up))
end

@testset "Operator along the samples Lf (MSSP 2018)" begin
    IP = SourceEstimation
    Random.seed!(14)
    ny, nu, nf = 14, 10, 8
    Hs = [randn(ComplexF64, ny, nu) for _ in 1:nf]
    U = zeros(ComplexF64, nu, nf); U[4, :] .= 1
    Y = reduce(hcat, [Hs[j] * U[:, j] for j in 1:nf]) .+ 0.01randn(ComplexF64, ny, nf)
    Lf = diff_operator(nf, 1)
    pb, pv = InverseProblem(Hs, Y), InverseProblem(blockdiag(sparse.(Hs)...), vec(Y))
    @test IP.sample_coupling(Lpq(2, 0.5; Lc = Lf)) isa IP.SmoothedSamples
    @test IP.sample_coupling(Groups(1:5 => Lq(1.0), 6:10 => Lpq(2, 0.5; Lc = Lf))) isa IP.SmoothedSamples
    @test IP.strategy(pb, Multiplicative(Lpq(2, 0.5; Lc = Lf))) isa IP.Assembled
    # native Lf = vectorized problem with L = kron(Lf, I)
    a = solve(pb, Multiplicative(Lpq(2, 0.5; Lc = Lf)); init = 1e-2, precision = true)
    b = solve(pv, Multiplicative(Lpq(2, 0.5; L = space_sample_operator(nu, nf; Lc = Lf), samples = nf));
              init = 1e-2, precision = true)
    @test vec(a.u) ≈ b.u && a.λ ≈ b.λ && size(a.u) == (nu, nf)
    # sparse precision; marginal blocks (block solves) or full covariance
    @test a.precision isa SparseMatrixCSC && a.precision ≈ b.precision
    Σb = posterior_covariance(b)                                     # vectorized: one block
    @test posterior_covariance(a; full = true) ≈ Σb ≈ solve_identity(Matrix(a.precision))
    Σa = posterior_covariance(a)
    @test length(Σa) == nf && size(Σa[1]) == (nu, nu)
    @test all(Σa[j] ≈ Σb[(j-1)*nu+1:j*nu, (j-1)*nu+1:j*nu] for j in 1:nf)
    @test posterior_std(a) ≈ reshape(sqrt.(real(diag(Σb))), nu, nf)
    lo, up = credible_interval(a; nsamples = 200)
    @test size(lo) == (nu, nf)
    # joint samples (sparse Cholesky R⁻¹ z): empirical covariance → full covariance
    X = reshape(posterior_samples(a, 40_000; rng = Xoshiro(2)), nu * nf, :)
    Xc = X .- vec(a.u)
    @test isapprox(Xc * Xc' / size(X, 2), Σb; rtol = 0.05)
    # space–time (dense): marginal blocks per time step from the dense covariance
    Hst, Yst = randn(ny * 4, nu * 4), randn(ny, 4)
    sm = solve(InverseProblem(Hst, Yst), Additive(Lpq(2, 1); λ = 0.1); precision = true)
    Σm, Σf = posterior_covariance(sm), posterior_covariance(sm; full = true)
    @test length(Σm) == 4 && Σm[3] ≈ Σf[2nu+1:3nu, 2nu+1:3nu] && Σf ≈ solve_identity(Matrix(sm.precision))
    # groups, per-point noise variances
    r = 0.01 .+ rand(ny)
    a = solve(pb, Multiplicative(Groups(1:5 => Lpq(2, 0.5; Lc = Lf), 6:10 => Lq(1.0))); R = r, init = 1e-2)
    b = solve(pv, Multiplicative(Groups(sample_rows(1:5, nu, nf) => Lpq(2, 0.5; L = space_sample_operator(5, nf; Lc = Lf), samples = nf),
                                        sample_rows(6:10, nu, nf) => Lq(1.0))); R = repeat(r, nf), init = 1e-2)
    @test vec(a.u) ≈ b.u
    # space–time problem (dense convolution matrix), spatial and temporal operators
    nt = 6
    Ht, Yt = randn(ny * nt, nu * nt), randn(ny, nt)
    Lsp, Lt = diff_operator(nu, 2; npts = 5), diff_operator(nt, 1)
    a = solve(InverseProblem(Ht, Yt), Additive(Lpq(2, 1; L = Lsp, Lc = Lt); λ = 0.1))
    b = solve(InverseProblem(Ht, vec(Yt)),
              Additive(Lpq(2, 1; L = space_sample_operator(nu, nt; L = Lsp, Lc = Lt), samples = nt); λ = 0.1))
    @test vec(a.u) ≈ b.u
    # errors
    @test_throws ArgumentError solve(InverseProblem(Hs[1], Y[:, 1]), Multiplicative(Lpq(2, 0.5; Lc = Lf)))
    @test_throws ArgumentError Lpq(2, 0.5; Lc = Lf, samples = 3)
    @test_throws DimensionMismatch solve(pb, Multiplicative(Lpq(2, 0.5; Lc = diff_operator(nf + 1, 1))))
    @test_throws ArgumentError solve(pv, Multiplicative(Lpq(2, 0.5; Lc = Lf)))
    # sparse heuristic on H L⁻¹ (invertible L) = dense heuristic (generalized SVD)
    Hov = randn(ComplexF64, 30, 12)
    S = IP.MatrixSmoothing(sparse(diff_operator(12, 1) + 0.5I))
    cs = IP.linear_cache(InverseProblem(sparse(Hov), randn(ComplexF64, 30)))
    cd = IP.linear_cache(InverseProblem(Hov, randn(ComplexF64, 30)))
    @test IP.select_parameter(Heuristic(), cs, S, ones(12, 1)) ≈ IP.select_parameter(Heuristic(), cd, S, ones(12, 1)) rtol = 1e-3
end

@testset "Multiplicative ℓp,q regularization (port of lpq_reg)" begin
    IP = SourceEstimation
    # direct port of lpq_reg, with the IR weights and the damping rule of the package
    function lpq_reg_ref(A, b, p, q, r)
        S = Diagonal(1 ./ sqrt.(r))
        A, b = [S * a for a in A], S * b
        nf = length(A); nb, nx = size(A[1])
        Af = cat(A...; dims = (1, 2)); bf = b[:]
        AtA, Atb = Af'Af, Af'bf
        λ = norm(2Atb, Inf)
        X0 = (AtA + λ * I) \ Atb
        ε = IP.damping(X0)
        W = zeros(nx, nf)
        X = similar(X0)
        for _ in 1:50
            s = IP.reweight!(W, Lpq(p, q), reshape(X0, nx, nf), ε)
            λ = norm(bf - Af * X0)^2 / s
            X = (AtA + λ * Diagonal(vec(W))) \ Atb
            crit = norm(X - X0, 1) / norm(X0, 1)
            X0 = X
            crit < 1e-8 && break
        end
        P = [solve_identity(A[f]'A[f] + λ * Diagonal(W[:, f])) for f in 1:nf]
        return reshape(X, nx, nf), P, λ
    end
    Random.seed!(13)
    ωs = range(2000, 9000, length = 5)
    Hs = [beam_frf(ω) for ω in ωs]
    U = zeros(ComplexF64, 25, length(ωs)); U[17, :] .= 1
    Y0 = reduce(hcat, [Hs[j] * U[:, j] for j in eachindex(ωs)])
    r = (0.05 * maximum(abs, Y0))^2 .* (0.5 .+ rand(size(Y0, 1)))   # one variance per point
    Y = Y0 .+ sqrt.(r) .* randn(ComplexF64, size(Y0))
    Xr, Pr, λr = lpq_reg_ref(Hs, Y, 2.0, 0.5, r)
    s = solve(InverseProblem(Hs, Y), Multiplicative(Lpq(2, 0.5)); R = r, init = LambdaMax(),
              maxiter = 50, tol = 1e-8, precision = true)   # stopping rule of the reference (crit < 1e-8)
    @test s.u ≈ Xr rtol = 1e-8
    @test s.λ ≈ λr rtol = 1e-8
    @test all(posterior_covariance(s)[f] ≈ Pr[f] for f in eachindex(ωs))
    # per-point variances: vector, Diagonal or diagonal matrix ny × ny
    for R in (Diagonal(r), Matrix(Diagonal(r)))
        @test solve(InverseProblem(Hs, Y), Multiplicative(Lpq(2, 0.5)); R, init = LambdaMax(), maxiter = 50, tol = 1e-8).u ≈ s.u
    end
    @test_throws ArgumentError Additive(Lq(1.0); λ = LambdaMax())
end

@testset "Quadratic additive regularization: closed form" begin
    Random.seed!(16)
    H, y = randn(20, 12), randn(20)
    prob = InverseProblem(H, y)
    # fixed λ, multi-parameter λ and parameter choice: one linear solve, no IR iteration
    s = solve(prob, Additive(Lq(2.0); λ = 0.3))
    @test s.iterations == 0 && s.converged && s.u ≈ (H'H + 0.3I) \ (H'y)
    s = solve(prob, Additive(Groups(1:6 => Lq(2.0), 7:12 => Lq(2.0)); λ = [0.1, 1.0]))
    @test s.iterations == 0 && s.u ≈ (H'H + Diagonal([fill(0.1, 6); fill(1.0, 6)])) \ (H'y)
    s = solve(prob, Additive(Lq(2.0); λ = GCV()))
    @test s.iterations == 0 && s.u ≈ (H'H + s.λ * I) \ (H'y)
    # not quadratic: IR iterations
    @test solve(prob, Additive(Lq(1.0); λ = 0.3)).iterations > 0
end
