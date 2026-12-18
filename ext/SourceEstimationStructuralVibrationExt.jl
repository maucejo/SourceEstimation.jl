"""
StructuralVibration.jl extension of SourceEstimation.jl: convolution matrix of a discrete-time
state-space model `DiscreteStateSpace`, loaded automatically with StructuralVibration.
"""
module SourceEstimationStructuralVibrationExt

import SourceEstimation: convolution_matrix
using StructuralVibration: DiscreteStateSpace

# z_{k+1} = Ad z_k + Bd u_k + Bdp u_{k+1}: input at two consecutive steps, B = (Bp, Bm) = (Bdp, Bd)
# (Bdp = 0 for ZOH and BLH: standard model)
convolution_matrix(dss::DiscreteStateSpace, C::AbstractMatrix{<:Number}, D::AbstractMatrix{<:Number}, nt::Integer) =
    convolution_matrix(dss.Ad, (dss.Bdp, dss.Bd), C, D, nt)

convolution_matrix(dss::DiscreteStateSpace, C::AbstractMatrix{<:Number}, nt::Integer) =
    convolution_matrix(dss.Ad, (dss.Bdp, dss.Bd), C, nt)

end
