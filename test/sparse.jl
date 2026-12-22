@testset "Sparse system: in-place assembly" begin
    IP = SourceEstimation
    rng = Xoshiro(1)
    for T in (Float64, ComplexF64), ns in (1, 3)
        n = 8
        H = blockdiag([sparse(randn(rng, T, 10, n)) for _ in 1:ns]...)
        c = IP.linear_cache(InverseProblem(H, randn(rng, T, 10, ns)))
        for S in (IP.IdentitySmoothing(), IP.MatrixSmoothing(sparse(diff_operator(n, 2))))
            sys = IP.linear_system(c, S)
            nout = S isa IP.IdentitySmoothing ? n : size(S.L, 1)
            for _ in 1:2                                        # second call: same pattern, new weights
                D = rand(rng, nout, ns)
                A = Matrix(IP.sparse_system_matrix(c, S, vec(D)))
                @test Matrix(IP.assemble_sparse!(sys, vec(D))) ≈ A
                U = IP.weighted_solve!(zeros(T, n, ns), sys, D)
                @test vec(U) ≈ A \ c.Hty
                @test IP.inverse_apply(IP.last_factor(sys, D), Matrix{T}(I, n * ns, n * ns)) ≈ solve_identity(A)
            end
        end
    end
end

@testset "Sparse operator with an operator along the samples (Lc)" begin
    rng = Xoshiro(2)
    ns = 6
    Hs = [randn(rng, 8, 5) for _ in 1:ns]
    Y = reduce(hcat, [Hj * [0, 1, 0, 0, 0.0] for Hj in Hs]) .+ 0.01 .* randn(rng, 8, ns)
    f = Additive(Lpq(2.0, 1.0; Lc = diff_operator(ns, 1)); λ = 0.1)
    s = solve(InverseProblem(blockdiag(sparse.(Hs)...), Y), f; maxiter = 500)
    @test s.u ≈ solve(InverseProblem(Hs, Y), f; maxiter = 500).u
    @test size(s.u) == (5, ns)
end
