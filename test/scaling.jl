# Bayesian formulations: resolution in normalized units (src/utils/scaling.jl)
@testset "Independence of the units" begin
    rng = Xoshiro(1)
    a, b = 1e-6, 1e4              # u → a u, H → b H, hence y → a b y
    quiet(g) = with_logger(g, NullLogger())
    for T in (Float64, ComplexF64), (ny, nu) in ((30, 25), (18, 25))
        H = beam_frf((ωn5 + ωn6) / 2; ny, nu)
        T <: Real && (H = real(H))
        u = zeros(T, nu)
        u[9] = 1
        y0 = H * u
        σ = 0.05norm(y0) / sqrt(ny)
        y = y0 .+ σ .* randn(rng, T, ny)
        L = diff_operator(nu, 1)
        noises = ((nothing, nothing), (σ^2 * I, (a * b * σ)^2 * I))
        for f in (Bayesian(Lq(1.0)), Bayesian(Lq(1.0); q = Fixed()), Bayesian(Lq(1.0; L); q = Fixed()), Bayesian(ARD())),
            (R1, R2) in noises

            s1 = quiet(() -> solve(InverseProblem(H, y), f; R = R1, precision = true, maxiter = 30))
            s2 = quiet(() -> solve(InverseProblem(b * H, a * b * y), f; R = R2, precision = true, maxiter = 30))
            @test s2.u ≈ a * s1.u rtol = 1e-5
            q = f.prior isa ARD ? 2.0 : s1.hyper.q
            f.prior isa ARD || @test s2.hyper.q ≈ s1.hyper.q rtol = 1e-6
            @test s2.hyper.τs ≈ s1.hyper.τs ./ a .^ q rtol = 1e-4
            @test s2.hyper.τn ≈ (R1 === nothing ? s1.hyper.τn / (a * b)^2 : 1.0) rtol = 1e-5
            @test posterior_covariance(s2) ≈ a^2 * posterior_covariance(s1) rtol = 1e-4
            @test s1.λ ≈ s1.hyper.τs ./ s1.hyper.τn
        end
        # numerical initial parameter λ of ‖y - Hu‖² + λ‖u‖^q, in the units of the problem
        s1 = quiet(() -> solve(InverseProblem(H, y), Bayesian(ARD()); init = 1e-3 * opnorm(H)^2))
        s2 = quiet(() -> solve(InverseProblem(b * H, a * b * y), Bayesian(ARD()); init = 1e-3 * b^2 * opnorm(H)^2))
        @test s2.u ≈ a * s1.u rtol = 1e-5
        s1 = quiet(() -> solve(InverseProblem(H, y), Bayesian(Lq(2.0); q = Fixed()); init = 1e-3 * opnorm(H)^2))
        s2 = quiet(() -> solve(InverseProblem(b * H, a * b * y), Bayesian(Lq(2.0); q = Fixed()); init = 1e-3 * b^2 * opnorm(H)^2))
        @test s2.u ≈ a * s1.u rtol = 1e-5
    end
end

@testset "Independence of the units: sparse operator, Gibbs sampler" begin
    rng = Xoshiro(2)
    # powers of two: the normalized problems are the same to the last bit, hence the same chains
    a, b = 2.0^-20, 2.0^14
    ny, nu = 20, 12
    H = randn(rng, ny, nu)
    u = zeros(nu)
    u[4] = 1
    y = H * u .+ 0.05 .* randn(rng, ny)
    quiet(g) = with_logger(g, NullLogger())
    for f in (Bayesian(Lq(1.0)), Bayesian(ARD()))
        s1 = quiet(() -> solve(InverseProblem(sparse(H), y), f))
        s2 = quiet(() -> solve(InverseProblem(b * sparse(H), a * b * y), f))
        @test s2.u ≈ a * s1.u rtol = 1e-8
    end
    for (f, u_step) in ((Bayesian(Lq(1.0); q = Fixed()), ModeApproximation()), (Bayesian(Lq(1.0)), ScaleMixture()),
                        (Bayesian(ARD()), ModeApproximation()))
        alg() = Gibbs(; nsamples = 60, burnin = 40, nchains = 2, rng = Xoshiro(5), u_step)
        s1 = quiet(() -> solve(InverseProblem(H, y), f, alg()))
        s2 = quiet(() -> solve(InverseProblem(b * H, a * b * y), f, alg()))
        @test s2.u ≈ a * s1.u rtol = 1e-6
        @test s2.hyper.τn ≈ s1.hyper.τn / (a * b)^2 rtol = 1e-6
        q = f.prior isa ARD ? 2.0 : s1.posterior.q
        @test s2.posterior.τs ≈ s1.posterior.τs ./ a .^ q rtol = 1e-6
        @test s2.hyper.rhat_τs ≈ s1.hyper.rhat_τs rtol = 1e-6
    end
end

@testset "Hyperparameters fixed by the user keep their units" begin
    rng = Xoshiro(3)
    H = 1e3 .* randn(rng, 20, 8)
    y = randn(rng, 20)
    # Gaussian prior, all hyperparameters known: closed form
    s = solve(InverseProblem(H, y), Bayesian(Lq(2.0); τn = 4.0, τs = 1e5, q = Fixed()); precision = true)
    @test s.u ≈ (4H'H + 1e5I) \ (4H'y)
    @test s.hyper.τn == 4 && s.hyper.τs == [1e5]
    @test s.precision ≈ 4H'H + 1e5I
end

@testset "Shapes of the Gibbs sampler independent of the unit of the unknown" begin
    # full conditional of q, τs integrated out: a change of unit only adds a constant to its logarithm
    IP = SourceEstimation
    la = log.(abs.(randn(Xoshiro(4), 20)))
    J(F, q, a) = IP.collapsed_shape_objective(F, q, la .+ log(a), 20)
    for F in (IP.RealField(), IP.ComplexField()), a in (1e2, 1e4)      # b ≪ Σ|vᵢ|^q
        Δ = [J(F, q, a) - J(F, q, 1) for q in (0.1, 0.5, 1.0, 2.0)]
        @test all(≈(Δ[1]; rtol = 1e-8), Δ)
    end
end

@testset "Noiseless data: rate b of the hyperpriors relative to the power of the data" begin
    H = beam_frf(1000.0; ny = 30, nu = 25)
    y = H[:, 8]
    for prior in (Lq(1.0), ARD()), a in (1.0, 2.0^-20)
        s = solve(InverseProblem(H, a * y), Bayesian(prior))
        @test s.converged && norm(s.u - a * I[1:25, 8]) < 1e-4 * a
        # residual ≪ b: τn = N / b, b = HYPER_B ‖y‖² / N
        @test s.hyper.τn ≈ 30^2 / (SourceEstimation.HYPER_B * norm(a * y)^2) rtol = 1e-2
    end
end
