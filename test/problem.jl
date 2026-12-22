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
