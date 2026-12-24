"""
    SourceEstimation

Regularized resolution of linear inverse problems `y = H u + n` in the time and
frequency domains (force reconstruction, source identification, …).

The whole public API boils down to one verb and four nouns:

```julia
prob = InverseProblem(H, y)                         # what to solve
reg  = Multiplicative(Groups(r1 => Lq(0.5),         # how to regularize
                             r2 => Lq(2.0; L = D)))
sol  = solve(prob, reg)                             # default algorithm
sol.u                                               # reconstructed field
```

* Problem:          [`InverseProblem`](@ref)
* Data preparation: [`convolution_matrix`](@ref) (space–time operator, from impulse responses or a state-space model), [`noise_variance`](@ref) (noise covariance `R`)
* Regularization terms (priors): [`Lq`](@ref), [`Lpq`](@ref), [`ARD`](@ref), [`Groups`](@ref)
* Formulations:     [`Additive`](@ref), [`Multiplicative`](@ref), [`Bayesian`](@ref)
* Parameter choice: [`LCurve`](@ref), [`GCV`](@ref), [`BayesEstimator`](@ref), [`UCurve`](@ref), [`Reginska`](@ref), [`BayesianLCurve`](@ref), [`Discrepancy`](@ref), [`UPRE`](@ref), [`SCurve`](@ref), [`Heuristic`](@ref)
* Algorithms:       [`IR`](@ref), [`MAP`](@ref), [`Gibbs`](@ref) (full Bayesian inference)
* Result:           [`InverseSolution`](@ref)
* Ill-posedness:    [`ill_posedness`](@ref) (discrete Picard condition, conditioning)
* Analysis:         [`parameter_analysis`](@ref) (choice of the parameter), [`filter_analysis`](@ref) (filter factors)
* Visualization:    [`picardplot`](@ref), [`lcurveplot`](@ref), [`criterionplot`](@ref), [`filterplot`](@ref), [`convergenceplot`](@ref), [`chainplot`](@ref), [`solutionplot`](@ref) (Makie extension: load a Makie backend first)
* Performance:      [`relative_error`](@ref), [`correlation`](@ref), [`precision_metric`](@ref), [`accuracy_metric`](@ref), [`performance_ratio`](@ref)
"""
module SourceEstimation

using LinearAlgebra
using Random: Random, AbstractRNG
using SparseArrays: SparseArrays, AbstractSparseMatrix, SparseMatrixCSC, sparse, spdiagm, blockdiag, findnz, rowvals, nonzeros, nzrange
using Statistics: quantile, median, mean
using SpecialFunctions: loggamma, digamma, erfinv, besselkx

# Types ------------------------------------------------------------------------------------
include("types/problem.jl")      # forward operators, InverseProblem
export InverseProblem

include("types/priors.jl")       # regularization terms / priors
export Lq, Lpq, ARD, Groups

include("types/choices.jl")      # regularization parameter choice rules
export LCurve, GCV, BayesEstimator, UCurve, Reginska, BayesianLCurve, Discrepancy, UPRE, SCurve, Heuristic, LambdaMax
export MarginalMAP, MaximumCurvature, MinimumSpeed, MaximumAngularSpeed   # criteria and hyperpriors of the Bayesian L-curve
export GammaPrior, InverseGammaPrior, SquareRootPrior

include("types/formulations.jl") # additive, multiplicative, Bayesian formulations
export Additive, Multiplicative, Bayesian, Estimated, Fixed

include("types/algorithms.jl")   # resolution algorithms
export IR, MAP, Gibbs, ModeApproximation, ScaleMixture

include("types/solution.jl")     # result type
export InverseSolution

# Utilities (internal) ----------------------------------------------------------------------
include("utils/smoothing.jl") # assembled smoothing operator of the groups
include("utils/noise.jl")     # noise covariance, whitening
include("utils/linsolve.jl")  # caches, weighted Tikhonov solves, posterior covariance
include("utils/sparsesolve.jl") # sparse operators: sparse Cholesky (CHOLMOD)
include("utils/minimize.jl")         # 1D minimization: Brent, refined grid search
include("utils/spectrum.jl")  # SVD / GSVD of the standard-form problem
include("utils/regparam.jl")  # parameter choice rules
include("utils/weights.jl")   # IR weights (reweight!), damping ε, penalty values
include("utils/bayes.jl")     # real / complex Bayesian model
include("utils/scaling.jl")   # normalized units of the Bayesian solvers

include("utils/trace.jl")     # trace of the iterations
export SolverTrace, SolverWeights

include("utils/fdiff.jl")    # finite-difference smoothing operators
export fd_weights, diff_operator, space_sample_operator, sample_rows

include("utils/data.jl")     # data preparation: convolution matrix, noise variance
export convolution_matrix, noise_variance

include("utils/posterior.jl")  # posterior precision, perturbation–optimization, block solves
include("utils/uncertainty.jl") # posterior samples and credible intervals
include("utils/mcmc.jl")        # Gamma draws, constrained HMC, chain diagnostics, MCMC posterior
export posterior_std, posterior_covariance, posterior_samples, credible_interval

include("indicators/performance.jl") # trueness, precision and accuracy of a reconstruction
export relative_error, correlation, precision_metric, accuracy_metric, performance_ratio

include("indicators/ill_posedness.jl") # discrete Picard condition, conditioning, SVD decay
export ill_posedness, IllPosedness

include("indicators/parameter_analysis.jl") # choice of the parameter, filter factors
export parameter_analysis, ParameterAnalysis, RuleAnalysis, filter_analysis, FilterAnalysis

include("indicators/prior.jl") # prior distribution at the solution
export prior_analysis, PriorAnalysis, prior_precision

# Visualization (implemented in the Makie extension, ext/SourceEstimationMakieExt.jl) -----------
include("visualization/plots.jl")
export picardplot, picardplot!, lcurveplot, lcurveplot!, criterionplot, filterplot, filterplot!
export convergenceplot, chainplot, priorplot, solutionplot, solutionplot!

# Solvers -------------------------------------------------------------------------------------
include("solvers/ir.jl") # IR algorithm: additive and multiplicative formulations

include("solvers/map.jl") # MAP: hierarchical Bayesian formulation
include("solvers/elementwise.jl") # element-wise Bayesian (RVR)
include("solvers/gibbs.jl")       # full Bayesian inference: hybrid Gibbs sampler
include("solvers/strategy.jl")    # resolution strategy: joint / frequency by frequency
export solve

function __init__()
    Base.Experimental.register_error_hint(plot_error_hint, MethodError)
end

end
