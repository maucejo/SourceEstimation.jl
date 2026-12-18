# Data preparation: helpers to set up an inverse problem from simulated or measured data.
#
#   * `convolution_matrix` assembles sampled impulse responses into the block lower-triangular (Toeplitz) operator of a space–time problem, acting on vec(U) (U is nu × nt).
#   * `noise_variance` gives the variance of a white noise added at a prescribed signal-to-noise ratio (the convention of `agwn` in StructuralVibration.jl), to be passed to `solve` as `R`.

"""
    convolution_matrix(h, Δt)

Block lower-triangular (Toeplitz) convolution matrix of a space–time problem, built from sampled impulse responses. With `nt` time steps `t_k = (k - 1) Δt`, the discrete convolution reads

    y(t_k) = Σ_{l ≤ k} h(t_k - t_l) u(t_l) Δt

so that `vec(Y) = H vec(U)`, where `Y` is the `ny × nt` matrix of the responses and `U` the `nu × nt` matrix of the sources (rows = points, columns = time steps). `InverseProblem(H, Y)` then defines a space–time problem whose unknown is a `nu × nt` matrix.

The impulse responses may come from any model (modal, finite elements) or from measurements; the first time sample must correspond to `t = 0`.

**Inputs**
- `h` - `AbstractArray{<:Number, 3}` or `AbstractVector{<:Number}`: impulse responses, `h[i, j, k]` being the response of point `i` to a unit impulse at point `j`, sampled at `t_k`, of size `ny × nu × nt` (a vector of length `nt` for a single input and a single output)
- `Δt` - `Real`: time step

**Outputs**
- `H` - `Matrix`: convolution matrix, of size `(ny nt) × (nu nt)`

**Example**
```julia
# Modal impulse responses h(t) = Σₙ ϕm,ₙ ϕr,ₙᵀ hₙ(t) (unit modal masses), hₙ sampled on t
h = stack(ϕm * Diagonal([hn[k] for hn in hmodes]) * transpose(ϕr) for k in eachindex(t))
H = convolution_matrix(h, step(t))
prob = InverseProblem(H, Y)          # Y: ny × nt measurements
```
"""
convolution_matrix(h::AbstractArray{<:Number, 3}, Δt::Real) = block_convolution(h, Δt)

convolution_matrix(h::AbstractVector{<:Number}, Δt::Real) = convolution_matrix(reshape(h, 1, 1, :), Δt)

"""
    convolution_matrix(A, B, C, D, nt)
    convolution_matrix(A, B, C, nt)
    convolution_matrix(dss::DiscreteStateSpace, C, D, nt)
    convolution_matrix(dss::DiscreteStateSpace, C, nt)

Block lower-triangular (Toeplitz) convolution matrix of a space–time problem, built from the discrete-time state-space model

    x_{k+1} = A x_k + B u_k
    y_k     = C x_k + D u_k

over the `nt` time steps `t_1, …, t_nt` following an initial time `t_0` at which the state and the input vanish (`x_0 = 0`, `u_0 = 0`, as in MSSP 2019, Eq. (20)). Its blocks are the Markov parameters of the model: `D` on the diagonal and `C A^(m-1) B` on the `m`-th block subdiagonal, so that `vec(Y) = H vec(U)` with `Y` the `ny × nt` matrix of the outputs and `U` the `nu × nt` matrix of the inputs. The time step is contained in the discretization of the model: unlike the method on impulse responses, the blocks are not multiplied by `Δt`. A continuous-time model must be discretized first (zero-order hold, time integration scheme, …).

Some discretizations give models in which the input enters at two consecutive time steps, e.g. a first-order hold (FOH) or a time integration scheme (Newmark, generalized-α, …):

    x_{k+1} = A x_k + Bp u_{k+1} + Bm u_k
    y_k     = C x_k + D u_k

They are handled by passing `B = (Bp, Bm)`, with or without `D`: with `z_k = x_k - Bp u_k`, the model is the standard one with the input matrix `A Bp + Bm` and the feedthrough `D + C Bp`. The blocks are therefore `D + C Bp` on the diagonal and `C A^(m-1) (A Bp + Bm)` on the `m`-th block subdiagonal (MSSP 2019, Eqs. (17)–(20), where `Bp`, `Bm` and `C` are denoted `B⁺`, `B⁻` and `O`, and `D = 0`).

With StructuralVibration.jl loaded, the discrete-time model may also be given as a `DiscreteStateSpace` (built with `c2d` or `ss_model`/`ss_modal_model`), whose state equation `z_{k+1} = Ad z_k + Bd u_k + Bdp u_{k+1}` gives `A = Ad` and `B = (Bdp, Bd)`. The time step of a problem solved by StructuralVibration.jl from a zero initial state is `t_0` (first column of the force matrix, which must vanish): the measurements are the columns `2:end` of its solution.

For non-zero initial conditions (`x_0`, `u_0`), the free response of the model must be subtracted from the measurements before the inversion (MSSP 2019, Eq. (20)).

**Inputs**
- `A` - `AbstractMatrix`: state matrix, `n × n`
- `dss` - `DiscreteStateSpace`: discrete-time model of StructuralVibration.jl (in place of `A` and `B`)
- `B` - `AbstractMatrix` or `Tuple{AbstractMatrix, AbstractMatrix}`: input matrix `n × nu`, or input matrices `(Bp, Bm)` of the inputs at the steps `k + 1` and `k`, both `n × nu`
- `C` - `AbstractMatrix`: output (observation) matrix, `ny × n`
- `D` - `AbstractMatrix`: feedthrough matrix, `ny × nu` (zero when omitted)
- `nt` - `Integer`: number of time steps

**Outputs**
- `H` - `Matrix`: convolution matrix, of size `(ny nt) × (nu nt)`

**Example**
```julia
H = convolution_matrix(A, B, C, D, nt)          # x_{k+1} = A x_k + B u_k, y_k = C x_k + D u_k
H = convolution_matrix(A, (Bp, Bm), C, nt)      # generalized-α, y_k = C x_k (MSSP 2019)
H = convolution_matrix(A, (Bp, Bm), C, D, nt)   # e.g. FOH discretization, y_k = C x_k + D u_k
prob = InverseProblem(H, Y)                     # Y: ny × nt measurements

using StructuralVibration                       # Bdp ≠ 0 for FOH(): input at two consecutive steps
dss = c2d(ss_model(K, M, Cv), Δt, FOH())        # state z = [x; ẋ], Cv: damping matrix
H = convolution_matrix(dss, [I zeros(n, n)], nt) # displacements of the n degrees of freedom
```

**References**
- M. Aucejo, O. De Smet, J.-F. Deü. On a space-time regularization for force reconstruction problems. *Mechanical Systems and Signal Processing*, 118:549–567, 2019. [doi:10.1016/j.ymssp.2018.09.002](https://doi.org/10.1016/j.ymssp.2018.09.002)
"""
function convolution_matrix(A::AbstractMatrix{<:Number}, B::AbstractMatrix{<:Number},
                            C::AbstractMatrix{<:Number}, D::AbstractMatrix{<:Number}, nt::Integer)
    check_state_space(A, B, C, D)
    return block_convolution(markov_parameters(A, B, C, D, nt), true)
end

# Input at two consecutive steps (FOH, time integration schemes, MSSP 2019, Eq. (17)): z_k = x_k - Bp u_k
# gives z_{k+1} = A z_k + (A Bp + Bm) u_k and y_k = C z_k + (D + C Bp) u_k
function convolution_matrix(A::AbstractMatrix{<:Number}, B::Tuple{AbstractMatrix{<:Number}, AbstractMatrix{<:Number}},
                            C::AbstractMatrix{<:Number}, D::AbstractMatrix{<:Number}, nt::Integer)
    Bp, Bm = B
    size(Bp) == size(Bm) || throw(DimensionMismatch("Bp and Bm must have the same size, got $(size(Bp)) and $(size(Bm))"))
    check_state_space(A, Bp, C, D)
    return convolution_matrix(A, A * Bp + Bm, C, D + C * Bp, nt)
end

function convolution_matrix(A::AbstractMatrix{<:Number}, B::Union{AbstractMatrix{<:Number}, Tuple{AbstractMatrix{<:Number}, AbstractMatrix{<:Number}}},
                            C::AbstractMatrix{<:Number}, nt::Integer)
    Bu = input_matrix(B)
    D = zeros(promote_type(eltype(C), eltype(Bu)), size(C, 1), size(Bu, 2))
    return convolution_matrix(A, B, C, D, nt)
end

input_matrix(B::AbstractMatrix) = B
input_matrix(B::Tuple) = first(B)

function check_state_space(A, B, C, D)
    n = LinearAlgebra.checksquare(A)
    size(B, 1) == n || throw(DimensionMismatch("B must have $n rows (size of A), got $(size(B, 1))"))
    size(C, 2) == n || throw(DimensionMismatch("C must have $n columns (size of A), got $(size(C, 2))"))
    size(D) == (size(C, 1), size(B, 2)) || throw(DimensionMismatch("D must be $(size(C, 1)) × $(size(B, 2)), got $(size(D))"))
    return nothing
end

# Markov parameters of (A, B, C, D): h[:, :, 1] = D, h[:, :, m + 1] = C A^(m-1) B
function markov_parameters(A, B, C, D, nt::Integer)
    nt >= 1 || throw(ArgumentError("the number of time steps must be positive, got $nt"))
    T = promote_type(eltype(A), eltype(B), eltype(C), eltype(D))
    h = zeros(T, size(D)..., nt)
    h[:, :, 1] .= D
    AmB = Matrix{T}(B)
    for m in 2:nt
        mul!(view(h, :, :, m), C, AmB)
        m < nt && (AmB = A * AmB)
    end
    return h
end

# Block lower-triangular Toeplitz matrix of the blocks h[:, :, k] (lag k - 1), scaled by s
function block_convolution(h::AbstractArray{<:Number, 3}, s::Number)
    ny, nu, nt = size(h)
    H = zeros(promote_type(eltype(h), typeof(s)), ny * nt, nu * nt)
    for k in 1:nt # lag t_k - t_l = (k - 1) Δt
        hk = view(h, :, :, k)
        for l in 1:(nt - k + 1)
            rows = (k + l - 2) * ny + 1:(k + l - 1) * ny
            cols = (l - 1) * nu + 1:l * nu
            H[rows, cols] .= hk .* s
        end
    end
    return H
end

"""
    noise_variance(x, snr_dB)

Variance of a white noise added to the noise-free signal `x` with a signal-to-noise ratio of `snr_dB` decibels:

    σ² = mean(|x|²) / 10^(snr_dB / 10)

The mean is taken along the last dimension, as in `agwn` of StructuralVibration.jl: one variance for a vector, one variance per row (measurement point) for a matrix `ny × ns` (frequencies or time steps). The result is the noise covariance expected by the keyword `R` of [`solve`](@ref): `σ² * I` for a vector, the vector of the variances (one per measurement point) for a matrix.

**Inputs**
- `x` - `AbstractVector` or `AbstractMatrix`: noise-free signal
- `snr_dB` - `Real`: signal-to-noise ratio, in dB

**Outputs**
- `σ²` - `Real` (vector `x`) or `Vector` (matrix `x`, one variance per row): noise variance

**Example**
```julia
y0 = H * uref
y = agwn(y0, 30) # StructuralVibration.jl
sol = solve(InverseProblem(H, y), Bayesian(Lq(1.0)); R = noise_variance(y0, 30) * I)
```
"""
noise_variance(x::AbstractVector{<:Number}, snr_dB::Real) = mean(abs2, x) / 10^(snr_dB / 10)
noise_variance(x::AbstractMatrix{<:Number}, snr_dB::Real) = vec(mean(abs2, x; dims = 2)) ./ 10^(snr_dB / 10)
