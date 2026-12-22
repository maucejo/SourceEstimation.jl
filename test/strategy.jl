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
