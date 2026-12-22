@testset "Posterior precision and sampling (Cholesky / perturbation–optimization)" begin
    IP = SourceEstimation
    Random.seed!(15)
    # over-determined problems (dense Cholesky): standard sampling u + R⁻¹ z / √τn
    for T in (Float64, ComplexF64)
        H, y = randn(T, 12, 6), randn(T, 12)
        s = solve(InverseProblem(H, y), Additive(Lq(2.0); λ = 0.5); precision = true)
        @test s.posterior.F isa LinearAlgebra.Cholesky
        Σ = solve_identity(Matrix(s.precision))
        X = posterior_samples(s, 60_000; rng = Xoshiro(4))
        Xc = X .- s.u
        @test isapprox(Xc * Xc' / size(X, 2), Σ; rtol = 0.05)
    end
    # noise precision of the additive / multiplicative formulations ("Force reconstruction — a Bayesian
    # perspective"): 1 with R, most probable value given λ otherwise, τn = N / yᴴ(I + H D⁻¹ Hᴴ)⁻¹ y
    for T in (Float64, ComplexF64), (ny, nu) in ((30, 10), (10, 30))
        σ, λ = 0.1, 0.01
        H = randn(T, ny, nu)
        τns = map(1:50) do _
            u = randn(T, nu)                                   # Gaussian prior of unit variance: λ = σ²
            y = H * u + σ * randn(T, ny)
            s = solve(InverseProblem(H, y), Additive(Lq(2.0); λ); precision = true)
            @test s.hyper.τn ≈ ny / real(dot(y, (I + H * H' / λ) \ y))
            @test s.precision ≈ s.hyper.τn * (H' * H + λ * I)
            @test s.hyper.τs ≈ [λ * s.hyper.τn]                 # q = 2: λ = τs / τn, real or complex
            @test solve(InverseProblem(H, y), Additive(Lq(2.0); λ = 1.0); R = σ^2 * I).hyper.τn == 1
            s.hyper.τn
        end
        @test 0.7 < sort(τns)[end ÷ 2] * σ^2 < 1.4   # median
    end
    let H = [randn(ComplexF64, 12, 5) for _ in 1:3], Y = randn(ComplexF64, 12, 3)
        s = solve(InverseProblem(H, Y), Multiplicative(Lq(1.0)))
        @test length(s.hyper.τn) == 3 && all(>(0), s.hyper.τn)    # one noise precision per frequency
        @test size(s.hyper.τs) == (1, 3) && vec(s.hyper.τs) ≈ s.λ .* s.hyper.τn   # complex: λ = τs / τn
    end
    # groups, q ≠ 2: λ_g = 2 τs_g / (q_g τn) (real), τs_g / τn (complex)
    for T in (Float64, ComplexF64)
        H, Y = [randn(T, 20, 10) for _ in 1:3], randn(T, 20, 3)   # Lpq: frequencies solved jointly
        s = solve(InverseProblem(H, Y), Additive(Groups(1:4 => Lq(1.0), 5:10 => Lpq(2, 0.5)); λ = [0.1, 0.2]))
        k = T <: Real ? [1.0, 0.5] ./ 2 : [1.0, 1.0]
        @test s.hyper.τs ≈ k .* [0.1, 0.2] .* s.hyper.τn
    end
    # under-determined problems (Woodbury identity), with L = I and an invertible L
    for T in (Float64, ComplexF64), Lt in (Lq(2.0), Lq(2.0; L = diff_operator(12, 1) + 0.5I))
        H, y = randn(T, 6, 12), randn(T, 6)
        s = solve(InverseProblem(H, y), Additive(Lt; λ = 0.5); precision = true)
        @test s.posterior.F isa IP.WoodburyFactor
        Σ = solve_identity(Matrix(s.precision))
        @test posterior_covariance(s) ≈ Σ
        @test posterior_std(s) ≈ sqrt.(real(diag(Σ)))
        X = posterior_samples(s, 60_000; rng = Xoshiro(3))
        Xc = X .- s.u
        @test isapprox(Xc * Xc' / size(X, 2), Σ; rtol = 0.05)
    end
    @test_throws ArgumentError posterior_std(solve(InverseProblem(randn(6, 4), randn(6)), Additive(Lq(2.0); λ = 0.5)))
end
