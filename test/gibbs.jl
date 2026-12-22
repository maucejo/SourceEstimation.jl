@testset "Full Bayesian inference: Gibbs sampler (MSSP 2018)" begin
    # the short chains of these tests trigger convergence warnings: shown only where tested (@test_logs)
    logger = global_logger(ConsoleLogger(stderr, Logging.Error))
    SE = SourceEstimation
    @test_throws ArgumentError Gibbs(nchains = 1, nsamples = 1)
    @test_throws ArgumentError Gibbs(burnin = -1)
    @test_throws ArgumentError Gibbs(thin = 0)
    @test_throws ArgumentError Gibbs(leapfrog = 0)
    @test_throws ArgumentError Gibbs(nchains = 0)
    @test Gibbs().nchains == 4 && SE.with_rng(Gibbs(nchains = 2), Xoshiro(1)).nchains == 2

    # Gamma draws (Marsaglia–Tsang): mean α/β, variance α/β²
    rng = Xoshiro(1)
    for (α, β) in ((3.5, 2.0), (0.4, 1.0))
        x = [SE.rand_gamma(rng, α, β) for _ in 1:200_000]
        @test isapprox(sum(x) / length(x), α / β; rtol = 0.01)
        @test isapprox(sum(abs2, x .- α / β) / length(x), α / β^2; rtol = 0.03)
    end

    # gradient of the potential energy of the HMC update (Eq. (B.4)) vs finite differences
    v = randn(Xoshiro(2), 20)
    la = log.(abs.(v))
    for F in (SE.RealField(), SE.ComplexField()), q in (0.3, 1.0, 1.7)
        h = 1e-6
        fd = (SE.shape_objective(F, q + h, 3.0, la, 20) - SE.shape_objective(F, q - h, 3.0, la, 20)) / 2h
        @test isapprox(SE.shape_gradient(F, q, 3.0, la, 20), fd; rtol = 1e-6)
    end

    # reflection on the bounds of the truncated hyperprior
    for x in (1e17, -3e20, Inf, NaN)                                    # diverging trajectory: rejected, within the bounds
        xr, pr = SE.reflect(x, 1.0, (0.05, 2.0))
        @test xr == 0.05 && isnan(pr)
    end
    @test all(SE.reflect(2.5, 1.0, (0.0, 2.0)) .≈ (1.5, -1.0))
    @test all(SE.reflect(-0.3, 1.0, (0.0, 2.0)) .≈ (0.3, -1.0))
    @test all(SE.reflect(4.7, 1.0, (0.0, 2.0)) .≈ (0.7, 1.0))
    @test isnan(SE.reflect(Inf, 1.0, (0.0, 2.0))[2])

    # diagnostics: i.i.d. chain (ESS ≈ n), AR(1) chain (τ_int = (1 + ρ)/(1 - ρ)), constant chain
    x = randn(Xoshiro(3), 20_000)
    @test isapprox(SE.effective_sample_size(x), 20_000; rtol = 0.1)
    @test abs(SE.geweke(x)) < 4
    ρ = 0.8
    z = zeros(50_000)
    for i in 2:length(z)
        z[i] = ρ * z[i-1] + randn(rng)
    end
    @test isapprox(SE.autocorrelation_time(z), (1 + ρ) / (1 - ρ); rtol = 0.15)
    @test isnan(SE.effective_sample_size(ones(100))) && isnan(SE.geweke(ones(100)))

    # standard formulation (q = 2, τn, τs fixed): the u-step is exact and the chain samples the
    # Gaussian posterior of the closed form
    Random.seed!(7)
    n, m, σ = 6, 20, 0.5
    for T in (Float64, ComplexF64)
        H = randn(T, m, n)
        y = H * randn(T, n) + σ * randn(T, m)
        reg = Bayesian(Lq(2.0); τn = 1.0, τs = 1.0, q = Fixed())
        Σexact = solve_identity(H'H / σ^2 + I)
        s = solve(InverseProblem(H, y), reg, Gibbs(nchains = 1, nsamples = 20_000, burnin = 10, rng = Xoshiro(5)); R = σ^2 * I)
        @test s.posterior isa SE.MCMCPosterior
        @test s.precision === nothing && isempty(s.history)
        @test s.iterations == 20_010
        @test isapprox(s.u, Σexact * (H'y) / σ^2; atol = 0.03)          # median = mean
        @test isapprox(posterior_covariance(s), Σexact; atol = 0.03)
        @test posterior_std(s) ≈ sqrt.(real(diag(posterior_covariance(s))))
        @test size(posterior_samples(s)) == (n, 20_000)
        @test size(posterior_samples(s, 100)) == (n, 100)
        @test_throws ArgumentError posterior_samples(s, 30_000)
        @test s.hyper.q == [2.0] && s.hyper.τn == 1 && s.hyper.τs == [1.0]
        @test isnan(s.hyper.acceptance_q[1]) && isnan(s.hyper.geweke_τn)
        @test s.converged                       # nothing sampled but u
    end

    # complete formulation, real and complex beam (sparse source): the source and the noise
    # precision are recovered, and the reference lies in the credible intervals
    Random.seed!(2)
    for T in (Float64, ComplexF64)
        H = T <: Real ? real(beam_frf(1000.0; ny = 30, nu = 25)) : beam_frf(1000.0; ny = 30, nu = 25)
        u = zeros(T, 25); u[8] = 1
        y0 = H * u
        σ = 0.03norm(y0) / sqrt(30)
        y = y0 + σ * randn(T, 30)
        prob = InverseProblem(H, y)
        for prior in (Lq(1.0), ARD())
            s = solve(prob, Bayesian(prior), Gibbs(nchains = 1, nsamples = 1500, burnin = 500, rng = Xoshiro(3)))
            @test norm(s.u - u) / norm(u) < 0.05
            @test 0.5 < s.hyper.τn * σ^2 < 2
            lo, up = credible_interval(s)
            @test all(real(lo) .<= real(u) .<= real(up))
            @test size(lo) == size(u)
            if prior isa Lq
                @test s.hyper.q[1] < 1                                 # sparse source
                @test 0.3 < s.hyper.acceptance_q[1] < 0.99
                @test length(s.λ) == 1 && s.hyper.ess_q[1] > 10
                @test size(s.posterior.q) == (1, 1500)
            else
                @test size(s.λ) == (25, 1) && size(s.hyper.τs) == (25, 1)
                @test size(s.posterior.q) == (0, 1500) && size(s.posterior.τs) == (25, 1500)
            end
        end
    end

    # groups, fixed shapes (extended formulation), initialization by another formulation or a
    # solution, thinning; reproducibility with a seeded generator
    Random.seed!(3)
    H = beam_frf(1000.0; ny = 30, nu = 25)
    u = zeros(ComplexF64, 25); u[8] = 1
    y = H * u + 0.03norm(H * u) / sqrt(30) * randn(ComplexF64, 30)
    prob = InverseProblem(H, y)
    G = Groups(1:12 => Lq(0.5), 13:25 => Lq(2.0))
    alg() = Gibbs(nchains = 1, nsamples = 300, burnin = 200, thin = 2, rng = Xoshiro(11))
    # default start: MAP with the shapes of the prior (Eq. (24))
    ℓ1 = Additive(Lq(1.0); λ = GCV())
    se = solve(prob, Bayesian(G; q = Fixed()), alg())
    @test se.u == solve(prob, Bayesian(G; q = Fixed()), alg(); init = Bayesian(G; q = Fixed())).u
    @test se.hyper.q == [0.5, 2.0] && all(isnan, se.hyper.acceptance_q)
    @test se.iterations == 200 + 300 * 2 && size(se.posterior.u) == (25, 1, 300)
    @test norm(solve(prob, Bayesian(G), alg(); init = Bayesian(G)).u - u) / norm(u) < 0.1
    # influence of the starting point: an initial solution too regularized leads the MAP to the degenerate mode u ≈ 0, where the chain stays
    s0 = solve(prob, Bayesian(Lq(1.0); q = Fixed()); init = 10opnorm(H)^2)
    @test norm(s0.u) < 1e-3
    @test norm(solve(prob, Bayesian(G), alg(); init = s0).u - u) / norm(u) > 0.5
    se = solve(prob, Bayesian(G; q = Fixed()), alg(); init = ℓ1)
    @test argmax(abs.(se.u)) == 8 && norm(se.u - u) / norm(u) < 0.1
    sa = solve(prob, Bayesian(G), alg(); init = ℓ1)
    @test argmax(abs.(sa.u)) == 8 && norm(sa.u - u) / norm(u) < 0.1
    s0 = solve(prob, Multiplicative(G))
    @test solve(prob, Bayesian(G), alg(); init = s0).u == solve(prob, Bayesian(G), alg(); init = s0).u
    @test_throws ArgumentError solve(prob, Bayesian(G), alg(); init = 1.0)
    @test_throws DimensionMismatch solve(prob, Bayesian(G), alg(); init = solve(InverseProblem(H[:, 1:20], y), Additive(Lq(2.0))))
    @test_throws ArgumentError solve(prob, Bayesian(Lpq(1.0, 2.0)), alg())

    # space–frequency: one chain per frequency (threaded, one generator per frequency)
    Hs = [beam_frf(ω; ny = 30, nu = 25) for ω in (900.0, 1000.0, 1100.0)]
    Y = reduce(hcat, [Hj * u + 0.03norm(Hj * u) / sqrt(30) * randn(ComplexF64, 30) for Hj in Hs])
    pf = InverseProblem(Hs, Y)
    sf = solve(pf, Bayesian(Lq(1.0)), Gibbs(nchains = 1, nsamples = 400, burnin = 200, rng = Xoshiro(7)); init = ℓ1)
    @test size(sf.u) == (25, 3) && size(sf.hyper.q) == (1, 3) && length(sf.hyper.τn) == 3
    @test all(argmax(abs.(sf.u[:, j])) == 8 for j in 1:3)
    @test sf.u == solve(pf, Bayesian(Lq(1.0)), Gibbs(nchains = 1, nsamples = 400, burnin = 200, rng = Xoshiro(7)); init = ℓ1).u
    @test size(solve(pf, Bayesian(Lq(1.0)), Gibbs(nchains = 1, nsamples = 50, burnin = 10)).u) == (25, 3)   # default start
    @test size(posterior_std(sf)) == (25, 3)
    @test size(posterior_samples(sf, 10)) == (25, 3, 10)
    @test size(credible_interval(sf)[1]) == (25, 3)
    @test length(posterior_covariance(sf)) == 3 && size(posterior_covariance(sf; full = true)) == (75, 75)
    # initialization by a frequency-by-frequency solution: column j starts the chain j
    s0 = solve(pf, Additive(Lq(1.0); λ = GCV()))
    @test size(solve(pf, Bayesian(Lq(1.0)), Gibbs(nchains = 1, nsamples = 50, burnin = 10); init = s0).u) == (25, 3)
    sa = solve(pf, Bayesian(ARD()), Gibbs(nchains = 1, nsamples = 200, burnin = 100, rng = Xoshiro(1)))
    @test size(sa.u) == (25, 3) && size(sa.hyper.τs) == (25, 3)

    # exact draw of u (ScaleMixture, Laplace prior as a Gaussian scale mixture) ---------------
    @test Gibbs().u_step isa ModeApproximation                     # default: MSSP 2018
    @test SE.with_rng(Gibbs(u_step = ScaleMixture()), Xoshiro(1)).u_step isa ScaleMixture
    # inverse Gaussian draws: mean μ, variance μ³/λ; Lévy limit (μ = Inf) of median λ / z₀.₇₅²
    x = [SE.rand_invgauss(rng, 2.0, 3.0) for _ in 1:200_000]
    @test isapprox(sum(x) / length(x), 2.0; rtol = 0.01)
    @test isapprox(sum(abs2, x .- 2.0) / length(x), 8 / 3; rtol = 0.05)
    xl = sort([SE.rand_invgauss(rng, Inf, 3.0) for _ in 1:100_001])
    @test isapprox(xl[50_001], 3.0 / 0.6744897501960817^2; rtol = 0.03)
    @test_throws DomainError SE.rand_invgauss(rng, NaN, 1.0)

    # fixed hyperparameters: the chain samples the exact posterior, whose moments are computed by
    # quadrature — real, 1 unknown and 3 data (normal equations); real, 2 unknowns and 1 datum
    # (Woodbury identity); complex, 1 unknown (2D grid on the complex plane)
    σ, τs = 0.5, 2.0
    fl = Bayesian(Lq(1.0); τn = 1.0, τs = τs, q = Fixed())
    algx = Gibbs(u_step = ScaleMixture(), nchains = 1, nsamples = 20_000, burnin = 200, rng = Xoshiro(8))
    for (Hq, yq) in ((reshape([1.0, 0.5, -0.3], 3, 1), [0.4, 0.1, 0.2]), ([1.0 0.6], [0.5]))
        n = size(Hq, 2)
        grid = range(-4, 4; length = n == 1 ? 8001 : 801)
        pts = n == 1 ? [[a] for a in grid] : [[a, b] for a in grid for b in grid]
        w = [exp(-norm(yq - Hq * p)^2 / (2σ^2) - τs * sum(abs, p)) for p in pts]
        w ./= sum(w)
        P = reduce(hcat, pts)
        m = P * w
        C = (P .- m) * Diagonal(w) * (P .- m)'
        sq = solve(InverseProblem(Hq, yq), fl, algx; R = σ^2 * I)
        X = reshape(posterior_samples(sq), n, :)
        mX = vec(sum(X; dims = 2)) ./ size(X, 2)
        @test isapprox(mX, m; atol = 0.02)
        @test isapprox((X .- mX) * (X .- mX)' ./ size(X, 2), C; rtol = 0.1)
    end
    hc = reshape(ComplexF64[1.0 + 0.2im, 0.5im, -0.3], 3, 1)
    yc = ComplexF64[0.4 - 0.1im, 0.1, 0.2im]
    grid = range(-3, 3; length = 601)
    pts = [complex(a, b) for a in grid for b in grid]
    w = [exp(-norm(yc - hc[:, 1] * z)^2 / σ^2 - τs * abs(z)) for z in pts]
    w ./= sum(w)
    m = sum(w .* pts)
    sq = solve(InverseProblem(hc, yc), fl, algx; R = σ^2 * I)
    X = vec(posterior_samples(sq))
    mX = sum(X) / length(X)
    @test isapprox(mX, m; atol = 0.02)
    @test isapprox(sum(abs2, X .- mX) / length(X), sum(w .* abs2.(pts .- m)); rtol = 0.1)

    # beam, Laplace prior with estimated precisions: the exact chain localizes the source (its
    # median, unlike the MAP, is spread over the neighbouring points), recovers the noise level, covers the reference, and spreads more than the Gaussian approximation
    # at the mode (near-zero variances of the components of the mode close to zero)
    Random.seed!(2)
    for T in (Float64, ComplexF64)
        Hb = T <: Real ? real(beam_frf(1000.0; ny = 30, nu = 25)) : beam_frf(1000.0; ny = 30, nu = 25)
        ub = zeros(T, 25); ub[8] = 1
        σb = 0.03norm(Hb * ub) / sqrt(30)
        pb = InverseProblem(Hb, Hb * ub + σb * randn(T, 30))
        fb = Bayesian(Lq(1.0); q = Fixed())
        sx = solve(pb, fb, Gibbs(u_step = ScaleMixture(), nchains = 1, nsamples = 2000, burnin = 500, rng = Xoshiro(3)))
        sm = solve(pb, fb, Gibbs(nchains = 1, nsamples = 2000, burnin = 500, rng = Xoshiro(3)))
        @test argmax(abs.(sx.u)) in 7:9          # the exact median is not sparse: spread around 8
        @test 0.5 < sx.hyper.τn * σb^2 < 2
        @test sx.hyper.q == [1.0] && isnan(sx.hyper.acceptance_q[1]) && size(sx.posterior.q) == (1, 2000)
        lo, up = credible_interval(sx)
        @test count(real(lo) .<= real(ub) .<= real(up)) >= 23
        @test sum(posterior_std(sx)) > sum(posterior_std(sm))
    end

    # groups Lq(1) / Lq(2), one chain per frequency, reproducibility; shapes not supported (q > 2)
    Gx = Groups(1:12 => Lq(1.0), 13:25 => Lq(2.0))
    algg() = Gibbs(u_step = ScaleMixture(), nchains = 1, nsamples = 200, burnin = 100, rng = Xoshiro(4))
    sg = solve(pf, Bayesian(Gx; q = Fixed()), algg(); init = ℓ1)
    @test size(sg.u) == (25, 3) && all(argmax(abs.(sg.u[:, j])) in 7:9 for j in 1:3)
    @test sg.u == solve(pf, Bayesian(Gx; q = Fixed()), algg(); init = ℓ1).u
    @test_throws ArgumentError solve(prob, Bayesian(Lq(3.0); q = Fixed()), algg())                  # q > 2
    @test_throws ArgumentError solve(prob, Bayesian(Lq(1.0); shape_bounds = (0.1, 3.0)), algg())   # bounds > 2

    # positive stable draws (Kanter): Laplace transform exp(-t^α); exponentially tilted stable
    # (fast rejection): Laplace transform exp(-c((λ + t)^α - λ^α))
    for α in (0.3, 0.7)
        S = [exp(SE.log_positive_stable(rng, α)) for _ in 1:200_000]
        for t in (0.3, 1.0, 3.0)
            @test isapprox(sum(exp.(-t .* S)) / length(S), exp(-t^α); atol = 0.005)
        end
    end
    for (α, cs, λ) in ((0.25, 2.0, 5.0), (0.5, 1.0, 0.0), (0.75, 3.0, 20.0))
        X = [exp(SE.log_tilted_stable(rng, α, cs, λ)) for _ in 1:100_000]
        for t in (0.5, 2.0)
            @test isapprox(sum(exp.(-t .* X)) / length(X), exp(-cs * ((λ + t)^α - λ^α)); atol = 0.006)
        end
    end
    @test SE.log_tilted_stable(rng, 1.0, 2.5, 3.0) ≈ log(2.5)
    @test_throws DomainError SE.log_tilted_stable(rng, 0.5, 1.0, -1.0)

    # any shape, fixed hyperparameters: exact posterior by quadrature (real q = 0.5, complex q = 1.5)
    for (T, qx) in ((Float64, 0.5), (ComplexF64, 1.5))
        hq = T <: Real ? reshape([1.0, 0.5, -0.3], 3, 1) : hc
        yq = T <: Real ? [0.4, 0.1, 0.2] : yc
        fq = Bayesian(Lq(qx); τn = 1.0, τs = τs, q = Fixed())
        gq = range(-4, 4; length = T <: Real ? 16001 : 801)
        ptsq = T <: Real ? collect(gq) : [complex(a, b) for a in gq for b in gq]
        cq, φq = T <: Real ? (0.5, 1 / qx) : (1.0, 1.0)
        wq = [exp(-cq * norm(yq - hq[:, 1] * z)^2 / σ^2 - φq * τs * abs(z)^qx) for z in ptsq]
        wq ./= sum(wq)
        mq = sum(wq .* ptsq)
        sq = solve(InverseProblem(hq, yq), fq, algx; R = σ^2 * I)
        X = vec(posterior_samples(sq))
        mX = sum(X) / length(X)
        @test isapprox(mX, mq; atol = 0.02)
        @test isapprox(sum(abs2, X .- mX) / length(X), sum(wq .* abs2.(ptsq .- mq)); rtol = 0.1)
    end

    # joint draw of (q, τs): gradient of the shape objective with τs integrated out, vs finite differences
    for F in (SE.RealField(), SE.ComplexField()), qd in (0.3, 1.0, 1.7)
        h = 1e-6
        fd = (SE.collapsed_shape_objective(F, qd + h, la, 20) - SE.collapsed_shape_objective(F, qd - h, la, 20)) / 2h
        @test isapprox(SE.collapsed_shape_gradient(F, qd, la, 20), fd; rtol = 1e-6)
    end
    # slice sampler: standard normal
    xs = zeros(50_000)
    for i in 2:length(xs)
        xs[i] = SE.slice_sample(rng, z -> -z^2 / 2, xs[i-1], 0.5)
    end
    @test abs(sum(xs) / length(xs)) < 0.03 && isapprox(sum(abs2, xs) / length(xs), 1; rtol = 0.05)
    # scale regions: disjoint groups only
    @test SE.disjoint_regions([[1, 2], [3]]) == [[1, 2], [3]] && SE.disjoint_regions([[1, 2], [2, 3]]) === nothing

    # estimated signal precision (scale moves, joint (q, τs) draws), one unknown, fixed τn: exact
    # posterior of u by quadrature, τs (and q) integrated out — p(u | y) ∝ exp(-‖y - hu‖²/(2σ²) - J(q, u))
    hs, ys, σs = reshape([1.0, 0.5, -0.3], 3, 1), [2.0, 1.1, -0.5], 0.2
    gs = filter(z -> abs(z) > 1e-9, collect(range(-1, 4; length = 20_000)))
    Jq(qv, z) = SE.collapsed_shape_objective(SE.RealField(), qv, [log(abs(z))], 1)
    lik = [-norm(ys - hs[:, 1] * z)^2 / (2σs^2) for z in gs]
    qgrid = range(0.05, 2.0; length = 400)
    for (fs, lp) in ((Bayesian(Lq(0.7); τn = 1.0, q = Fixed()), lik .- Jq.(0.7, gs)),
                     (Bayesian(Lq(0.7); τn = 1.0), lik .+ [(Lz = [-Jq(qv, z) for qv in qgrid]; maximum(Lz) + log(sum(exp.(Lz .- maximum(Lz))))) for z in gs]))
        ws = exp.(lp .- maximum(lp))
        ws ./= sum(ws)
        ms = sum(ws .* gs)
        ss = solve(InverseProblem(hs, ys), fs, Gibbs(u_step = ScaleMixture(), nchains = 1, nsamples = 30_000, burnin = 1000, rng = Xoshiro(12)); R = σs^2 * I)
        X = vec(posterior_samples(ss))
        mX = sum(X) / length(X)
        @test isapprox(mX, ms; atol = 0.01)
        @test isapprox(sum(abs2, X .- mX) / length(X), sum(ws .* (gs .- ms) .^ 2); rtol = 0.1)
    end

    # complete formulation (shapes estimated by HMC, exact draws of u): real and complex beam
    for T in (Float64, ComplexF64)
        Hb = T <: Real ? real(beam_frf(1000.0; ny = 30, nu = 25)) : beam_frf(1000.0; ny = 30, nu = 25)
        ub = zeros(T, 25); ub[8] = 1
        σb = 0.03norm(Hb * ub) / sqrt(30)
        pb = InverseProblem(Hb, Hb * ub + σb * randn(Xoshiro(6), T, 30))
        algc() = Gibbs(u_step = ScaleMixture(), nchains = 1, nsamples = 1000, burnin = 500, rng = Xoshiro(9))
        sc = solve(pb, Bayesian(Lq(1.0)), algc())
        @test sc.u == solve(pb, Bayesian(Lq(1.0)), algc()).u
        @test 0.05 <= minimum(sc.posterior.q) && maximum(sc.posterior.q) <= 2
        @test 0.1 < sc.hyper.acceptance_q[1] < 0.99
        @test 0.5 < sc.hyper.τn * σb^2 < 2
        @test argmax(abs.(sc.u)) in 7:9
    end
    # review of the exact sampler: scale regions of a general smoothing operator (columns acted on by
    # the rows of each group), L ≠ I with estimated τs (scale moves), runaway tilted stable draws
    Ls = SE.MatrixSmoothing(sparse([1.0 -1 0 0; 0 1 -1 0; 0 0 1 -1]))
    @test SE.scale_regions(Ls, [[1], [3]]) == [[1, 2], [3, 4]]
    @test SE.scale_regions(Ls, [[1], [2]]) === nothing                    # column 2 shared
    @test SE.scale_regions(SE.IdentitySmoothing(), [[1, 2], [3]]) == [[1, 2], [3]]
    @test_throws DomainError SE.log_tilted_stable(rng, 0.5, 1e12, 1e6)
    D1 = diff_operator(25, 1)
    algL() = Gibbs(u_step = ScaleMixture(), nchains = 1, nsamples = 300, burnin = 200, rng = Xoshiro(13))
    sL = solve(prob, Bayesian(Lq(1.0; L = D1); q = Fixed()), algL(); init = ℓ1)
    @test all(isfinite, sL.u) && sL.u == solve(prob, Bayesian(Lq(1.0; L = D1); q = Fixed()), algL(); init = ℓ1).u

    # multi-chain diagnostics (Vehtari et al. 2021; values checked against MCMCDiagnosticTools.jl):
    # i.i.d. chains, one shifted chain, AR(1) chains (ESS ≈ N (1 - ρ)/(1 + ρ)), constant chains, ties
    X = randn(Xoshiro(21), 2000, 4)
    @test SE.rhat(X) < 1.01 && isapprox(SE.ess_bulk(X), 8000; rtol = 0.1)
    @test SE.rhat(X .+ [0 0 0 1]) > 1.05
    @test SE.rhat(vcat(zeros(1000), ones(1000)) .+ 0.1randn(Xoshiro(22), 2000)) > 1.5   # trend in one chain (split)
    ρ = 0.8
    Z = zeros(20_000, 4)
    Z[1, :] = randn(Xoshiro(23), 4)
    for j in 1:4, i in 2:size(Z, 1)
        Z[i, j] = ρ * Z[i - 1, j] + sqrt(1 - ρ^2) * randn(rng)
    end
    @test isapprox(SE.ess_bulk(Z), length(Z) * (1 - ρ) / (1 + ρ); rtol = 0.15) && SE.rhat(Z) < 1.01
    @test isnan(SE.rhat(ones(100, 2))) && isnan(SE.ess_bulk(ones(100, 2)))
    @test size(SE.split_chains(randn(11, 3))) == (5, 6)
    r = [1, 2.5, 2.5, 4]
    @test vec(SE.rank_normalize([1.0 2.0; 2.0 3.0])) ≈ sqrt(2) .* SE.erfinv.(2 .* (r .- 3 / 8) ./ 4.25 .- 1)

    # several chains (default 4): pooled draws, reproducibility (whatever the number of threads),
    # one starting point per chain, single-chain criterion (Geweke)
    alg4() = Gibbs(nsamples = 300, burnin = 200, rng = Xoshiro(14))
    s4 = solve(prob, Bayesian(G; q = Fixed()), alg4(); init = ℓ1)
    @test size(s4.posterior.u) == (25, 1, 1200) && s4.posterior.nchains == 4 && size(s4.posterior.q) == (2, 1200)
    @test s4.iterations == 500 && length(s4.hyper.rhat_τs) == 2 && isnan(s4.hyper.rhat_q[1])
    @test s4.u == solve(prob, Bayesian(G; q = Fixed()), alg4(); init = ℓ1).u
    @test size(posterior_samples(s4)) == (25, 1200) && size(credible_interval(s4)[1]) == (25,)
    sv = solve(prob, Bayesian(G; q = Fixed()), Gibbs(nchains = 2, nsamples = 100, burnin = 50, rng = Xoshiro(1)); init = [ℓ1, solve(prob, Multiplicative(G))])
    @test size(sv.posterior.u, 3) == 200
    @test_throws ArgumentError solve(prob, Bayesian(G), Gibbs(nchains = 3); init = [ℓ1, ℓ1])
    sa4 = solve(prob, Bayesian(ARD()), Gibbs(nsamples = 200, burnin = 100, rng = Xoshiro(1)))
    @test size(sa4.posterior.τs) == (25, 800) && size(sa4.hyper.rhat_τs) == (25, 1) && isfinite(sa4.hyper.rhat_τn)

    # the dispersed starting points reveal the dependence of the approximate sampler on its start
    # (R̂ ≫ 1.01, warning), not the exact sampler; one warning per call, gathered over the frequencies
    Hb = beam_frf(1000.0; ny = 30, nu = 25)
    ub = zeros(ComplexF64, 25); ub[8] = 1
    pb = InverseProblem(Hb, Hb * ub + 0.03norm(Hb * ub) / sqrt(30) * randn(Xoshiro(6), ComplexF64, 30))
    sm = @test_logs (:warn, r"R̂ > 1.01") match_mode = :any solve(pb, Bayesian(Lq(1.0)), Gibbs(nsamples = 2000, burnin = 1000, rng = Xoshiro(1)))
    @test !sm.converged && sm.hyper.rhat_q[1] > 1.1
    # (the exact chains agree, but q and τs mix slowly near the lower bound: R̂ ≈ 1.01–1.03 for 20000 iterations)
    # (shapes bounded to 1, sparse source: on (0.05, 2), the posterior of q has a second mode near 2, rarely visited)
    sx = solve(pb, Bayesian(Lq(1.0); shape_bounds = (0.05, 1.0)), Gibbs(u_step = ScaleMixture(), nsamples = 2500, burnin = 5000, thin = 8, rng = Xoshiro(1)))
    @test sx.hyper.rhat_τn < 1.01 && sx.hyper.rhat_q[1] < 1.05 && sx.hyper.rhat_q[1] < sm.hyper.rhat_q[1] - 0.05
    @test_logs (:warn, r"of 3 samples") solve(pf, Bayesian(Lq(1.0)), Gibbs(nsamples = 100, burnin = 50, rng = Xoshiro(7)); init = ℓ1)
    @test_logs solve(pb, Bayesian(Lq(2.0); τn = 1.0, τs = 1.0, q = Fixed()), Gibbs(nsamples = 100, burnin = 10, rng = Xoshiro(1)))   # nothing sampled but u: no warning
    global_logger(logger)
end

@testset "Autocovariance of the chains" begin
    x = cumsum(randn(Xoshiro(1), 50))
    z = x .- sum(x) / 50
    @test all(SourceEstimation.autocovariance(z, k) ≈ sum(z[i] * z[i + k] for i in 1:50-k) / 50 for k in 0:49)
end
