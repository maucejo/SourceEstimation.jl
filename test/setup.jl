# Packages and helpers shared by the test files
using Aqua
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
