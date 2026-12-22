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
