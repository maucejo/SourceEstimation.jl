@testset "Aqua" begin
    Aqua.test_all(SourceEstimation)
end

@testset "Type stability of the kernels" begin
    IP = SourceEstimation
    rng = Xoshiro(1)
    D(L, n) = ones(L isa IP.IdentitySmoothing ? n : size(L.L, 1), 1)
    for T in (Float64, ComplexF64), (ny, nu) in ((12, 8), (6, 8)), store in (identity, sparse),
        L in (IP.IdentitySmoothing(), IP.MatrixSmoothing(sparse(diff_operator(8, 1))))

        c = IP.linear_cache(InverseProblem(store(randn(rng, T, ny, nu)), randn(rng, T, ny)))
        sys = @inferred IP.linear_system(c, L)
        U = zeros(T, nu, 1)
        W = D(L, nu)
        @test (@inferred IP.weighted_solve!(U, sys, W)) === U
        @test (@inferred IP.residual_norm2!(sys, U)) isa Float64
        reg = IP.Regularization(L, [collect(1:size(W, 1))], (Lq(1.0),), size(W, 1))
        st = @inferred IP.reweighting(sys, reg, Additive(Lq(1.0); λ = 0.1), U, [1e-3]; tol = 1e-4, maxiter = 3)
        @test size(st.U) == size(U)
        @test (@inferred IP.reweighting(sys, reg, Additive(Lq(1.0); λ = 0.1), U, [1e-3]; tol = 1e-4, maxiter = 3, rec = IP.TraceRecorder())).U == st.U
        s = @inferred IP.normalization(c, Estimated())
        @test (@inferred IP.normalize_cache(c, s)) isa typeof(c)
    end
end

@testset "Checks of the arguments" begin
    rng = Xoshiro(1)
    prob = InverseProblem(randn(rng, 10, 6), randn(rng, 10))
    # formulation and algorithm: the message names the compatible algorithms
    for (f, alg, name) in ((Additive(Lq(1.0); λ = 0.1), MAP(), "IR()"), (Multiplicative(Lq(1.0)), Gibbs(), "IR()"),
                           (Bayesian(Lq(1.0)), IR(), "Gibbs()"), (Bayesian(ARD()), MAP(), "element-wise"))
        @test_throws ArgumentError solve(prob, f, alg)
        err = try solve(prob, f, alg) catch e; e end
        @test occursin(name, sprint(showerror, err))
    end
    # zero data
    zero_prob = InverseProblem(randn(rng, 10, 6), zeros(10))
    for f in (Multiplicative(Lq(1.0)), Bayesian(Lq(1.0)), Bayesian(ARD()))
        @test_throws ArgumentError solve(zero_prob, f)
    end
    @test iszero(solve(zero_prob, Additive(Lq(1.0); λ = 0.1)).u)
    Y = randn(rng, 10, 4)
    Y[:, 3] .= 0
    err = try solve(InverseProblem([randn(rng, 10, 6) for _ in 1:4], Y), Multiplicative(Lq(1.0))) catch e; e end
    @test err isa ArgumentError && occursin("`y`) 3 are", err.msg)
    # precision is not used by the Gibbs sampler
    alg = Gibbs(nsamples = 20, burnin = 5, nchains = 1, rng = Xoshiro(1))
    @test_logs (:warn, r"precision = true") match_mode = :any solve(prob, Bayesian(Lq(2.0); q = Fixed()), alg; precision = true)
end

@testset "Convergence warning" begin
    rng = Xoshiro(1)
    Hs, Y = [randn(rng, 10, 6) for _ in 1:3], randn(rng, 10, 3)
    prob = InverseProblem(Hs[1], Y[:, 1])
    @test_logs (:warn, r"IR: no convergence after 1 iterations\.") solve(prob, Multiplicative(Lq(1.0)); maxiter = 1)
    @test_logs (:warn, r"MAP: no convergence") solve(prob, Bayesian(Lq(1.0)); maxiter = 1)
    @test_logs (:warn, r"ElementWise: no convergence") solve(prob, Bayesian(ARD()); maxiter = 1)
    @test_logs (:warn, r"for 3 of 3 samples") solve(InverseProblem(Hs, Y), Multiplicative(Lq(1.0)); maxiter = 1)
    @test_logs solve(prob, Additive(Lq(2.0); λ = 0.1))          # converged: no message
end
