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
