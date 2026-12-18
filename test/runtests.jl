using SourceEstimation
using LinearAlgebra
using Logging
using Random
using SparseArrays
using Test

# Simply supported beam, modal synthesis of the transfer functions
function beam_frf(ω; ny = 30, nu = 25, nmodes = 30, ξ = 0.01)
    xm = range(0, 1, length = ny + 2)[2:end-1]
    xr = range(0, 1, length = nu + 2)[2:end-1]
    ωn = [(n * π)^2 * 50 for n in 1:nmodes]
    return [sum(sin(n * π * xm[i]) * sin(n * π * xr[j]) / (ωn[n]^2 - ω^2 + 2im * ξ * ωn[n] * ω)
                for n in 1:nmodes) for i in 1:ny, j in 1:nu]
end

# Reference inverse by a factorization-based solve (no explicit inverse): A \ I
solve_identity(A) = Matrix(A) \ Matrix{eltype(A)}(I, size(A)...)

const ωn5, ωn6 = (5π)^2 * 50, (6π)^2 * 50

@testset "SourceEstimation.jl" begin
    @testset "Problem construction" begin
        H = randn(10, 6)
        @test size(InverseProblem(H, randn(10)).y) == (10,)
        @test_throws DimensionMismatch InverseProblem(H, randn(9))
        # space–time: H acts on vec(U), U is 3 × 2
        p = InverseProblem(randn(10, 6), randn(5, 2))
        @test SourceEstimation.unknown_size(p) == (3, 2)
        # space–frequency, vector of blocks or 3D array
        Hs = [randn(4, 3) for _ in 1:5]
        @test SourceEstimation.unknown_size(InverseProblem(Hs, randn(4, 5))) == (3, 5)
        @test SourceEstimation.unknown_size(InverseProblem(randn(4, 3, 5), randn(4, 5))) == (3, 5)
    end

    @testset "Data preparation" begin
        rng = Xoshiro(3)
        ny, nu, nt, Δt = 3, 2, 7, 0.1
        h = randn(rng, ny, nu, nt)
        U = randn(rng, nu, nt)
        H = convolution_matrix(h, Δt)
        @test size(H) == (ny * nt, nu * nt)
        # discrete convolution y(t_k) = Σ_{l ≤ k} h(t_k - t_l) u(t_l) Δt
        Y = [sum(h[i, j, k - l + 1] * U[j, l] * Δt for j in 1:nu, l in 1:k) for i in 1:ny, k in 1:nt]
        @test reshape(H * vec(U), ny, nt) ≈ Y
        # causality: block lower-triangular (blocks ny × nu)
        @test all(iszero(H[(k - 1) * ny + 1:k * ny, (l - 1) * nu + 1:l * nu]) for k in 1:nt, l in 1:nt if l > k)
        @test SourceEstimation.unknown_size(InverseProblem(H, Y)) == (nu, nt)
        # single input, single output: Toeplitz matrix of the impulse response
        hs = randn(rng, nt)
        @test convolution_matrix(hs, Δt) ≈ [i >= j ? hs[i - j + 1] * Δt : 0.0 for i in 1:nt, j in 1:nt]
        @test eltype(convolution_matrix(ComplexF64.(hs), Δt)) == ComplexF64

        # state-space model x_{k+1} = A x_k + B u_k, y_k = C x_k + D u_k, zero initial state
        n = 4
        A = 0.5 * randn(rng, n, n) / sqrt(n)
        B, C, D = randn(rng, n, nu), randn(rng, ny, n), randn(rng, ny, nu)
        x = zeros(n)
        Yss = similar(U, ny, nt)
        for k in 1:nt
            Yss[:, k] = C * x + D * U[:, k]
            x = A * x + B * U[:, k]
        end
        Hss = convolution_matrix(A, B, C, D, nt)
        @test size(Hss) == (ny * nt, nu * nt)
        @test reshape(Hss * vec(U), ny, nt) ≈ Yss
        # same matrix from the Markov parameters, without time step
        @test Hss ≈ convolution_matrix(SourceEstimation.markov_parameters(A, B, C, D, nt), 1.0)
        @test convolution_matrix(A, B, C, nt) ≈ convolution_matrix(A, B, C, zero(D), nt)
        @test_throws DimensionMismatch convolution_matrix(A, B, C, randn(ny, nu + 1), nt)
        @test_throws DimensionMismatch convolution_matrix(A, randn(n + 1, nu), C, D, nt)
        @test_throws DimensionMismatch convolution_matrix(randn(n, n + 1), B, C, D, nt)

        # input at two consecutive steps (FOH, generalized-α, MSSP 2019, Eq. (17), O = C):
        # x_{k+1} = A x_k + Bp u_{k+1} + Bm u_k, y_k = C x_k + D u_k, with x_0 = 0 and u_0 = 0
        Bp, Bm = randn(rng, n, nu), randn(rng, n, nu)
        x = Bp * U[:, 1]
        Yga, Yfoh = similar(U, ny, nt), similar(U, ny, nt)
        for k in 1:nt
            Yga[:, k] = C * x
            Yfoh[:, k] = C * x + D * U[:, k]
            k < nt && (x = A * x + Bp * U[:, k + 1] + Bm * U[:, k])
        end
        Hga = convolution_matrix(A, (Bp, Bm), C, nt)
        @test reshape(Hga * vec(U), ny, nt) ≈ Yga
        Hfoh = convolution_matrix(A, (Bp, Bm), C, D, nt)
        @test reshape(Hfoh * vec(U), ny, nt) ≈ Yfoh
        # blocks of MSSP 2019, Eq. (20) (D = 0): C Bp on the diagonal, C A^(m-1) (A Bp + Bm) below
        blk(k, l) = Hga[(k - 1) * ny + 1:k * ny, (l - 1) * nu + 1:l * nu]
        @test blk(1, 1) ≈ C * Bp
        @test blk(2, 1) ≈ C * (A * Bp + Bm)
        @test blk(4, 2) ≈ C * A * (A * Bp + Bm)
        @test iszero(blk(1, 2))
        @test Hfoh ≈ Hga + kron(I(nt), D)
        @test_throws DimensionMismatch convolution_matrix(A, (Bp, randn(n, nu + 1)), C, nt)

        # noise variance: mean energy over the last dimension / SNR
        x = randn(rng, ComplexF64, 50)
        @test noise_variance(x, 20) ≈ sum(abs2, x) / 50 / 100
        X = randn(rng, 4, 60) .* [1, 2, 3, 4]
        σ² = noise_variance(X, 10)
        @test σ² ≈ [sum(abs2, X[i, :]) / 60 / 10 for i in 1:4]
        @test noise_variance(X[2, :], 10) ≈ σ²[2]
    end

    @testset "Regularization terms" begin
        @test_throws ArgumentError Lq(0.0)
        @test_throws ArgumentError Lq(3.0)
        @test_throws ArgumentError Lpq(2, 2.5)
        U = [1.0 -2.0; 0.0 3.0]
        @test SourceEstimation.penalty(Lq(1.0), U) ≈ 6
        @test SourceEstimation.penalty(Lpq(2, 1), U) ≈ sqrt(5) + 3
        @test SourceEstimation.penalty(Lpq(2, 2), U) ≈ SourceEstimation.penalty(Lq(2.0), U)
        G = Groups(1:1 => Lq(1.0), 2:2 => Lq(2.0))
        R = SourceEstimation.Regularization(G, 2)
        @test R.L isa SourceEstimation.IdentitySmoothing
        @test SourceEstimation.penalty(R, U) ≈ 3 + 9
        # one smoothing matrix per group, assembled into a global operator
        D = [1.0 -1.0]
        R = SourceEstimation.Regularization(Groups([1, 2] => Lq(2.0; L = D), [3] => Lq(1.0)), 3)
        @test Matrix(R.L.L) == [1 -1 0; 0 0 1]
        @test R.rows == [[1], [2]]
        @test_throws DimensionMismatch SourceEstimation.groups(Groups([1] => Lq(2.0; L = D), [2] => Lq(1.0)), 2)
        @test_throws ArgumentError SourceEstimation.groups(Groups(1:2 => Lq(1.0), 2:3 => Lq(2.0)), 3)
        @test_throws ArgumentError SourceEstimation.groups(Groups(1:2 => Lq(1.0)), 3)
    end

    @testset "Finite-difference operators" begin
        @test fd_weights(1.0, 3, 1) ≈ [-1.5 2 -0.5; -0.5 0 0.5; 0.5 -2 1.5]
        @test fd_weights(0.5, 3, 2) ≈ fill(4.0, 3) * [1 -2 1]
        @test_throws ArgumentError fd_weights(1.0, 3, 3)
        # 1D: one-sided and centered schemes, exact for polynomials of degree < npts
        @test Matrix(diff_operator(4, 1; npts = 2)) == [-1 1 0 0; 0 -1 1 0; 0 0 -1 1]
        @test diff_operator(5, 0) == sparse(1.0I, 5, 5)
        @test_throws ArgumentError diff_operator(5, 1; npts = 4)
        x = range(0, 2, length = 13)
        h = step(x)
        @test diff_operator(13, 1; h) * x .^ 2 ≈ 2x
        @test diff_operator(13, 2; h) * x .^ 2 ≈ fill(2, 11)            # 3-point: interior points
        @test diff_operator(13, 1; npts = 5, h) * x .^ 4 ≈ 4x .^ 3
        @test size(diff_operator(13, 2; npts = 3)) == (11, 13)
        @test diff_operator(13, 2; npts = 5, h) * x .^ 3 ≈ 6x                 # centered, n × n
        # 2D structured mesh, points in random order
        Random.seed!(10)
        P = shuffle([(xi, yi) for xi in range(0, 0.6, length = 7) for yi in range(0, 0.4, length = 5)])
        C = [first.(P) last.(P)]
        f = C[:, 1] .^ 2 .+ 3C[:, 2] .^ 2
        @test diff_operator(C, 1) * f ≈ 2C[:, 1]
        @test diff_operator(C, 2) * f ≈ 6C[:, 2]
        @test diff_operator(C, 2; order = 2) * f ≈ fill(6, 7 * (5 - 2))
        @test size(diff_operator(C, 1; npts = 2)) == (35 - 5, 35)
        @test_throws ArgumentError diff_operator([0.0 0; 1 0; 3 0], 1)    # non-uniform spacing
        # space–frequency / space–time operators of vectorized problems
        nu, ns = 6, 5
        Ux = randn(ComplexF64, nu, ns)
        Ls, Lx = diff_operator(ns, 1; npts = 2), diff_operator(nu, 2)
        @test space_sample_operator(nu, ns; Lc = Ls) * vec(Ux) ≈ vec(Ux * transpose(Ls))
        @test space_sample_operator(nu, ns; L = Lx) * vec(Ux) ≈ vec(Lx * Ux)
        @test space_sample_operator(nu, ns; L = Lx, Lc = Ls) * vec(Ux) ≈ vec(Lx * Ux * transpose(Ls))
        @test size(space_sample_operator(nu, ns; Lc = Ls)) == ((ns - 1) * nu, ns * nu)
        @test space_sample_operator(nu, ns) == sparse(1.0I, nu * ns, nu * ns)
        @test_throws DimensionMismatch space_sample_operator(nu, ns; Lc = diff_operator(ns + 1, 1))
        @test sample_rows([2, 4], nu, ns) == [2, 4, 8, 10, 14, 16, 20, 22, 26, 28]
        rows = [2, 3, 4]
        @test space_sample_operator(3, ns; Lc = Ls) * vec(Ux)[sample_rows(rows, nu, ns)] ≈
              vec(Ux[rows, :] * transpose(Ls))
        # space–frequency operator of MSSP 2018: Lf of Eq. (11), L = (I_N ⊗ Ls)(Lf ⊗ I_M) of
        # Eq. (15), regularization term ‖L F‖_{p,q}^q of Eq. (14)
        M, N, Δf = 6, 7, 2.0
        Lf11 = zeros(N, N); Lf11[1, 1:3] = [-1.5, 2, -0.5]; Lf11[N, N-2:N] = [0.5, -2, 1.5]
        for j in 2:N-1; Lf11[j, j-1], Lf11[j, j+1] = -0.5, 0.5; end
        Lsp, Lfr = diff_operator(M, 2), diff_operator(N, 1; h = Δf)
        @test Matrix(Lfr) ≈ Lf11 ./ Δf
        L15 = kron(sparse(I, N, N), Lsp) * kron(Lfr, sparse(I, M, M))
        @test L15 ≈ space_sample_operator(M, N; L = Lsp, Lc = Lfr)
        Fm = randn(ComplexF64, M, N)
        Ym = Lsp * Fm * transpose(Lfr)
        @test sum(norm(Ym[i, :], 1.5)^0.7 for i in axes(Ym, 1)) ≈
              SourceEstimation.penalty(Lpq(1.5, 0.7; samples = N), reshape(L15 * vec(Fm), :, 1))
        # use as smoothing operator of a group
        H = randn(40, 35)
        y = H * f
        L = diff_operator(C, 1)
        s = solve(InverseProblem(H, y), Additive(Groups(1:35 => Lq(2.0; L)); λ = 1e-3))
        @test s.u ≈ (H'H + 1e-3 * L'L) \ (H'y)
    end

    @testset "Formulations" begin
        @test_throws ArgumentError Additive(Lq(2.0); λ = -1.0)
        @test_throws ArgumentError Additive(Lq(2.0); λ = Heuristic())
        @test SourceEstimation.default_algorithm(Multiplicative(Lq(1.0))) isa IR
        @test SourceEstimation.default_algorithm(Bayesian(Lq(1.0))) isa MAP
    end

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
        t = sort(log.(SourceEstimation.lambda_grid(sp.γ)))
        for rule in (LCurve(), GCV(), BayesEstimator())
            J = SourceEstimation.criterion(rule, sp, length(y))
            λ = SourceEstimation.select_parameter(rule, sp, length(y))
            @test J(log(λ) / 2) <= minimum(J.(t))
        end
        s = solve(InverseProblem(H, y), Additive(Lq(2.0); λ = BayesEstimator()))
        @test s.λ > 0 && s.converged
        # non-square L: the null space of L is left unregularized
        Dx = diagm(12, 12, 0 => -ones(12), 1 => ones(11))[1:11, :]
        sp = SourceEstimation.spectrum(c, SourceEstimation.MatrixSmoothing(sparse(Dx)), ones(11, 1))
        @test sp.nfree == 1 && length(sp.γ) == 11
    end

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
        # reference: direct port of the original RVR implementation
        function rvr_ref(A, b)
            α, β, tol, maxit = 1.0, 1e-18, 1e-8, 200
            Atb, AtA = A'b, A'A
            X0 = (AtA + norm(2Atb, Inf) * I) \ Atb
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
            s = solve(InverseProblem(H, y), Bayesian(ARD()); R = σ^2 * I, precision = true)
            Xr, Pr = rvr_ref(H / σ, y / σ)
            @test s.u ≈ Xr rtol = 1e-6
            @test posterior_covariance(s) ≈ Pr rtol = 1e-6
            @test s.hyper.τn == 1
            # block-diagonal operator: one RVR per frequency
            Hs = [randn(T, ny, nu) for _ in 1:3]
            Y = reduce(hcat, [Hj * u + σ * randn(T, ny) for Hj in Hs])
            s = solve(InverseProblem(Hs, Y), Bayesian(ARD()); R = σ^2 * I, precision = true)
            for j in 1:3
                Xr, Pr = rvr_ref(Hs[j] / σ, Y[:, j] / σ)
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
        @test_throws MethodError solve(InverseProblem(randn(5, 4), randn(5)), Bayesian(Lq(2.0)), IP.ElementWise())
        # ARD with L ≠ I on pure noise: Lᴴ D L with weights up to 1e18 is numerically indefinite, the Cholesky factorization falls back to Bunch–Kaufman / LU (iterations go on), but the posterior quantities are not available
        Random.seed!(15)
        Hn, yn = randn(20, 12), randn(20)
        fn = Bayesian(ARD(L = diff_operator(12, 1)))
        @test all(isfinite, solve(InverseProblem(Hn, yn), fn).u)
        @test_throws ErrorException solve(InverseProblem(Hn, yn), fn; precision = true)
        # fallback chain of the dense solves
        A = [1.0 2.0; 2.0 1.0]                                   # symmetric indefinite
        x = [1.0, 0.0]
        @test IP.hermitian_ldiv!(copy(A), copy(x), B -> copyto!(B, A)) ≈ A \ x
        @test_throws ErrorException IP.hermitian_ldiv!(zeros(2, 2), copy(x), B -> fill!(B, 0))
    end

    @testset "Frequency-by-frequency resolution" begin
        IP = SourceEstimation
        @test IP.sample_coupling(Lq(1.0)) isa IP.IndependentSamples
        @test IP.sample_coupling(Lpq(2, 1)) isa IP.CoupledSamples
        @test IP.sample_coupling(Groups(1:2 => Lq(1.0), 3:4 => Lq(2.0))) isa IP.IndependentSamples
        @test IP.sample_coupling(Groups(1:2 => Lq(1.0), 3:4 => Lpq(2, 1))) isa IP.CoupledSamples
        Random.seed!(11)
        ωs = range(2000, 9000, length = 6)
        Hs = [beam_frf(ω) for ω in ωs]
        U = zeros(ComplexF64, 25, length(ωs)); U[17, :] .= 1
        Y0 = reduce(hcat, [Hs[j] * U[:, j] for j in eachindex(ωs)])
        σ2 = (0.05 .* abs.(Y0)) .^ 2 .+ 1e-30
        Y = Y0 .+ sqrt.(σ2) .* randn(ComplexF64, size(Y0))
        prob = InverseProblem(Hs, Y)
        loop(f, alg; kw...) = [solve(InverseProblem(Hs[j], Y[:, j]), f, alg; R = σ2[:, j], kw...) for j in eachindex(ωs)]
        # Lq: one problem per frequency, one adaptive parameter per frequency
        f = Multiplicative(Lq(0.5))
        s = solve(prob, f; R = σ2)
        ref = loop(f, IR())
        @test s.u ≈ reduce(hcat, [r.u for r in ref])
        @test s.λ ≈ [r.λ for r in ref] && length(s.λ) == length(ωs)
        @test s.hyper.iterations == [r.iterations for r in ref]
        @test s.converged == all(r.converged for r in ref)
        # MPMR with groups of Lq: one parameter per group and per frequency
        f = Multiplicative(Groups(1:12 => Lq(1.0), 13:25 => Lq(0.5)); multiparameter = true)
        @test size(solve(prob, f; R = σ2).λ) == (2, length(ωs))
        # Bayesian MAP: hyperparameters per frequency, covariance per frequency
        f = Bayesian(Lq(1.0))
        s = solve(prob, f; R = σ2, precision = true)
        ref = loop(f, MAP(); precision = true)
        @test s.u ≈ reduce(hcat, [r.u for r in ref])
        @test s.hyper.τn == [r.hyper.τn for r in ref]          # = 1: R exact
        @test size(s.hyper.q) == (1, length(ωs))
        @test length(posterior_covariance(s)) == length(ωs) && posterior_covariance(s)[2] ≈ posterior_covariance(ref[2])
        lo, up = credible_interval(s; nsamples = 200)
        @test size(lo) == size(U)
        # element-wise Bayesian: exactly one RVR per frequency
        s = solve(prob, Bayesian(ARD()); R = σ2)
        ref = loop(Bayesian(ARD()), SourceEstimation.ElementWise())
        @test s.u ≈ reduce(hcat, [r.u for r in ref])
        @test size(s.λ) == size(U) && size(s.hyper.τs) == size(U)
        # mixed norm: the space–frequency problem is solved as a whole (one parameter)
        s = solve(prob, Multiplicative(Lpq(2, 0.5)); R = σ2)
        @test s.λ isa Real && !haskey(s.hyper, :iterations)
        s = solve(prob, Multiplicative(Groups(1:12 => Lq(1.0), 13:25 => Lpq(2, 0.5))); R = σ2)
        @test s.λ isa Real
    end

    @testset "Sparse operators (vectorized space–frequency problems)" begin
        Random.seed!(12)
        ny, nu, nf = 12, 10, 8
        Hs = [randn(ComplexF64, ny, nu) for _ in 1:nf]
        U = zeros(ComplexF64, nu, nf); U[4, :] .= 1
        Y = reduce(hcat, [Hs[j] * U[:, j] for j in 1:nf]) .+ 0.01randn(ComplexF64, ny, nf)
        Hb = blockdiag(sparse.(Hs)...)
        y = vec(Y)
        v = rand(length(y)) .+ 0.5
        ps, pd = InverseProblem(Hb, y), InverseProblem(Matrix(Hb), y)
        @test ps.H isa SourceEstimation.SparseOperator
        # frequency smoothing L = Lf ⊗ I couples the frequencies
        Lf = kron(diff_operator(nf, 1), sparse(1.0I, nu, nu))
        Hd = Matrix(Hb)
        s = solve(ps, Additive(Lq(2.0; L = Lf); λ = 0.1); R = v, precision = true)
        A = Hd' * (Hd ./ v) + 0.1 * Matrix(Lf' * Lf)
        @test s.u ≈ A \ (Hd' * (y ./ v))
        @test posterior_covariance(s) ≈ solve_identity(A)
        # same results as the dense path
        for (f, alg, kw) in ((Multiplicative(Lq(0.5)), IR(), (init = 1e-2,)),
                             (Bayesian(Lq(1.0)), MAP(), (init = 1e-2,)),
                             (Bayesian(ARD()), SourceEstimation.ElementWise(), (;)))
            a, b = solve(ps, f, alg; kw..., precision = true), solve(pd, f, alg; kw..., precision = true)
            @test a.u ≈ b.u rtol = 1e-8
            @test posterior_covariance(a) ≈ posterior_covariance(b) rtol = 1e-6
        end
        # default initializations: heuristic estimate for the OMR and the MAP
        s = solve(ps, Multiplicative(Lq(0.5)))
        @test s.λ > 0 && all(argmax(abs.(reshape(s.u, nu, nf)[:, j])) == 4 for j in 1:nf)
        @test solve(ps, Bayesian(Lq(1.0))).hyper.τn > 0
        # 2-norm condition number estimate, heuristic consistent with the dense one
        A = sparse(Hermitian(Matrix(Hb' * Hb) + 0.1I))
        @test SourceEstimation.condest(A) ≈ cond(Matrix(A)) rtol = 1e-3
        @test SourceEstimation.condest(sparse([1.0 1; 1 1])) == Inf
        Hover = sparse(randn(ComplexF64, 30, 12))
        cs = SourceEstimation.linear_cache(InverseProblem(Hover, randn(ComplexF64, 30)))
        cd = SourceEstimation.linear_cache(InverseProblem(Matrix(Hover), randn(ComplexF64, 30)))
        W = ones(12, 1)
        @test SourceEstimation.select_parameter(Heuristic(), cs, SourceEstimation.IdentitySmoothing(), W) ≈
              SourceEstimation.select_parameter(Heuristic(), cd, SourceEstimation.IdentitySmoothing(), W) rtol = 1e-2
        # mixed norm on the vectorized problem: same model as the space–frequency problem
        pb = InverseProblem(Hs, Y)
        a = solve(pb, Multiplicative(Lpq(2, 0.5)); init = 1e-2)
        b = solve(ps, Multiplicative(Lpq(2, 0.5; samples = nf)); init = 1e-2)
        @test vec(a.u) ≈ b.u && a.λ ≈ b.λ && a.iterations == b.iterations
        @test SourceEstimation.penalty(Lpq(2, 0.5; samples = nf), reshape(vec(U), :, 1)) ≈
              SourceEstimation.penalty(Lpq(2, 0.5), U)
        @test_throws ArgumentError solve(ps, Multiplicative(Lpq(2, 0.5)); init = 1e-2)
        # groups of a vectorized problem, mixed norm combined with a frequency smoothing
        Ls = diff_operator(nf, 1)
        f = Multiplicative(Groups(sample_rows(1:5, nu, nf) => Lpq(2, 0.5; samples = nf),
                                  sample_rows(6:10, nu, nf) => Lpq(2, 1; L = space_sample_operator(5, nf; Lc = Ls),
                                                                   samples = size(Ls, 1))))
        @test solve(ps, f).converged
        @test_throws DimensionMismatch solve(ps, Multiplicative(Groups(sample_rows(1:5, nu, nf) => Lq(1.0),
            sample_rows(6:10, nu, nf) => Lpq(2, 1; L = space_sample_operator(5, nf; Lc = Ls), samples = 3))))
        # SVD-based parameter choice rules are not available
        @test_throws ArgumentError solve(ps, Additive(Lq(1.0); λ = LCurve()))
        @test_throws ArgumentError solve(ps, Multiplicative(Lq(1.0)); init = GCV())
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
        # default start: MAP with the shapes of the prior (Eq. (24)); the MAP with estimated shapes
        # of this problem is a degenerate mode (u ≈ 0, q → 0) where the chain stays
        ℓ1 = Additive(Lq(1.0); λ = GCV())
        se = solve(prob, Bayesian(G; q = Fixed()), alg())
        @test se.u == solve(prob, Bayesian(G; q = Fixed()), alg(); init = Bayesian(G; q = Fixed())).u
        @test se.hyper.q == [0.5, 2.0] && all(isnan, se.hyper.acceptance_q)
        @test se.iterations == 200 + 300 * 2 && size(se.posterior.u) == (25, 1, 300)
        @test norm(solve(prob, Bayesian(G), alg(); init = Bayesian(G)).u - u) / norm(u) > 0.5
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
        sx = solve(pb, Bayesian(Lq(1.0)), Gibbs(u_step = ScaleMixture(), nsamples = 2500, burnin = 5000, thin = 8, rng = Xoshiro(1)))
        @test sx.hyper.rhat_τn < 1.01 && sx.hyper.rhat_q[1] < 1.05 && sx.hyper.rhat_q[1] < sm.hyper.rhat_q[1] - 0.05
        @test_logs (:warn, r"of 3 samples") solve(pf, Bayesian(Lq(1.0)), Gibbs(nsamples = 100, burnin = 50, rng = Xoshiro(7)); init = ℓ1)
        @test_logs solve(pb, Bayesian(Lq(2.0); τn = 1.0, τs = 1.0, q = Fixed()), Gibbs(nsamples = 100, burnin = 10, rng = Xoshiro(1)))   # nothing sampled but u: no warning
        global_logger(logger)
    end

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
end

# Makie extension ---------------------------------------------------------------------------------
@testset "Plots without Makie: error hint" begin
    ip = ill_posedness(randn(Xoshiro(1), 20, 10), randn(Xoshiro(2), 20))
    err = try picardplot(ip); nothing catch e; e end
    @test err isa MethodError
    @test occursin("using CairoMakie", sprint(showerror, err))
end

using Makie

@testset "Makie extension: Picard plot" begin
    @test Base.get_extension(SourceEstimation, :SourceEstimationMakieExt) !== nothing
    rng = Xoshiro(3)
    H, y = randn(rng, 30, 12), randn(rng, 30)
    ip = ill_posedness(H, y)
    @test picardplot(ip) isa Makie.Figure
    @test picardplot(H, y; legend = false, figure = (; size = (400, 300))) isa Makie.Figure
    @test picardplot(InverseProblem(H, y); R = 0.5I, window = 3, components = :all, smoothed = false) isa Makie.Figure

    ax = Axis(Figure()[1, 1])
    @test picardplot!(ax, ip; components = 5) === ax
    @test length(ax.scene.plots) == 4 + (ip.picard_index > 0)   # σ, β, ratio, noise level, Picard index
    ax2 = Axis(Figure()[1, 1])
    picardplot!(ax2, ip; noise = false, index = false)
    @test length(ax2.scene.plots) == 3
    @test_throws ArgumentError picardplot(ip; components = :first)

    # zero coefficients (rank-deficient operator, no data) are skipped on the log scale
    @test picardplot(ill_posedness([1.0 0; 0 0; 0 0], zeros(3)); components = :all) isa Makie.Figure

    # space–frequency problem: one analysis per sample
    prob = InverseProblem([randn(rng, ComplexF64, 8, 5) for _ in 1:3], randn(rng, ComplexF64, 8, 3))
    @test picardplot(prob; sample = 2) isa Makie.Figure
    @test_throws ArgumentError picardplot(prob)
end

import StructuralVibration as SV

@testset "StructuralVibration extension: state-space convolution matrix" begin
    @test Base.get_extension(SourceEstimation, :SourceEstimationStructuralVibrationExt) !== nothing
    rng = Xoshiro(5)
    # 3-dof spring–mass chain, displacements of the 3 masses
    K = [2.0 -1 0; -1 2 -1; 0 -1 1] .* 1e4
    M = Diagonal([1.0, 2.0, 1.5]) |> Matrix
    Cv = 1e-4 * K + 0.5 * M
    nd, nt, Δt = 3, 40, 2e-3
    t = range(0, step = Δt, length = nt + 1)
    F = zeros(nd, nt + 1)
    F[:, 2:end] = randn(rng, nd, nt)              # zero input at t_0
    Cobs = [Matrix(1.0I, nd, nd) zeros(nd, nd)]   # z = [x; ẋ]
    for alg in (SV.ZOH(), SV.FOH())
        dss = SV.c2d(SV.ss_model(K, M, Cv), Δt, alg)
        H = convolution_matrix(dss, Cobs, nt)
        @test H ≈ convolution_matrix(dss.Ad, (dss.Bdp, dss.Bd), Cobs, nt)
        @test H ≈ convolution_matrix(dss, Cobs, zeros(nd, nd), nt)
        # time solver of StructuralVibration from a zero initial state: samples t_1, …, t_nt
        sol = SV.solve(SV.StateSpaceTimeProblem(K, M, Cv, F, (zeros(nd), zeros(nd)), t), alg; progress = false)
        @test reshape(H * vec(F[:, 2:end]), nd, nt) ≈ sol.u[:, 2:end]
    end
end
