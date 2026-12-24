# SourceEstimation.jl

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://maucejo.github.io/SourceEstimation.jl/)
[![Generic badge](https://img.shields.io/badge/Version-0.6.0-cornflowerblue.svg)]()
[![MIT License](https://img.shields.io/badge/License-MIT-forestgreen)](LICENSE)
[![Aqua QA](https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg)](https://github.com/JuliaTesting/Aqua.jl)

`SourceEstimation.jl` is a Julia package designed to solve regularized linear inverse problems of the form `y = H u + n` in the time and frequency domains. It is primarily intended for force reconstruction and source identification in structural dynamics and acoustics, but it can be used for any linear inverse problem. This package can be used for educational and research purposes. As a teacher, you can use it to illustrate regularization theory and its practical implementation. As a researcher, you can use it to compare regularization strategies on your own data.

> [!WARNING]
> The package is under active development and is developed as part of my research activities on source identification in structural dynamics and acoustics.

## Features

The package provides the following features:

### Problem definition

- **Frequency domain**
    - Single frequency problem (FRF matrix `H`, response vector `y`)
    - Multi-frequency problem (one FRF matrix per frequency, response matrix `Y`)

- **Time domain**
    - SISO problem (convolution matrix `H`, response vector `y`)
    - MIMO problem (block convolution matrix, response matrix `Y`)

- **Generic linear problem**
    - Any forward matrix `H` and data vector `y`

- **Data**
    - Real and complex data
    - Known noise covariance (scalar, variances, or full covariance of correlated channels)

### Regularization

- **Regularization terms (priors)**
    - `Lq` norm, `0 < q ≤ 2`, with an optional smoothing operator `L`
    - `Lpq` mixed norm (space–frequency or space–time sparsity)
    - Group (region-wise) regularization with one smoothing operator per group

- **Formulations**
    - Additive regularization (generalized Tikhonov)
        - Single parameter
        - Multi-parameter
    - Multiplicative regularization
        - Optimal Multiplicative Regularization (OMR)
        - Multi-Parameter Multiplicative Regularization (MPMR)
    - Bayesian regularization
        - Optimal Bayesian regularization (hierarchical model)
        - Element-wise Bayesian regularization: ARD prior (Relevance Vector Regression)
        - Estimated or fixed hyperparameters (noise precision, prior precision, prior shape)

- **Regularization parameter choice rules**
    - L-curve
    - Generalized Cross Validation (GCV)
    - Bayesian estimator
    - U-curve
    - Regińska's criterion
    - Bayesian L-curve (four criteria, three hyperpriors)
    - Morozov discrepancy principle and Unbiased Predictive Risk Estimator (UPRE), for a known noise level
    - S-curve, for a known level of the solution
    - Heuristic (initialization)

### Resolution algorithms

- **Algorithms**
    - Iteratively reweighted (IR) algorithm
    - Maximum a posteriori (MAP) estimation
    - Element-wise Bayesian algorithm (Sparse Bayesian Learning, Relevance Vector Regression)
    - Full Bayesian inference: hybrid Gibbs sampler (MSSP 2018), with Hamiltonian Monte Carlo for the prior shapes; sources drawn from the Gaussian approximation of their full conditional (as in the paper) or exactly through a Gaussian scale mixture (`u_step = ScaleMixture()`); several chains run in parallel and checked by R̂

- **Linear solvers**
    - Normal equations for overdetermined problems
    - Woodbury identity for underdetermined problems
    - SVD / GSVD of the standard-form problem
    - Multithreaded block-wise resolution for space–frequency problems

### Uncertainty quantification

- Posterior covariance (Gaussian approximation at the fixed point)
- Markov chains of the full Bayesian inference (sources and hyperparameters), with convergence diagnostics (R̂, effective sample sizes, Geweke test)
- Marginal posterior standard deviations
- Posterior samples
- Credible intervals

### Visualization

With [Makie](https://docs.makie.org) (`using CairoMakie`):

- Solutions, real or complex, along space, time or frequency, in 1D, 2D or 3D, with credible bands (`solutionplot`)
- Choice of the regularization parameter (`lcurveplot`, `criterionplot`)
- Convergence of the algorithms and of the Markov chains (`convergenceplot`, `chainplot`)
- Prior distribution at the solution (`priorplot`)
- Ill-posedness and filtering of the data (`picardplot`, `filterplot`)

## Quick start

```julia
using SourceEstimation

prob = InverseProblem(H, y) # H: matrix, y: vector

# Additive, multiplicative and Bayesian regularizations
sol = solve(prob, Additive(Lq(1.0); λ = BayesEstimator()))
sol = solve(prob, Multiplicative(Groups(inner => Lq(0.5), edges => Lq(2.0; L = D))))
sol = solve(prob, Multiplicative(Groups(inner => Lq(0.5), edges => Lq(2.0)); multiparameter = true))
sol = solve(prob, Bayesian(Lq(1.0)))
sol = solve(prob, Bayesian(Lq(1.0)), Gibbs(nsamples = 5000, burnin = 2000)) # full Bayesian inference
sol = solve(prob, Bayesian(Lq(1.0)), Gibbs(u_step = ScaleMixture()))         # exact draws of the sources

# Space–frequency problems: Hs[j] is the FRF matrix at frequency j
sol = solve(InverseProblem(Hs, Y), Multiplicative(Lq(0.5)))       # Lq: frequency by frequency
sol = solve(InverseProblem(Hs, Y), Multiplicative(Lpq(2, 0.5)))   # mixed norm: coupled problem

# Mixed norm with an operator along the frequencies (MSSP 2018): the problem is assembled
sol = solve(InverseProblem(Hs, Y), Multiplicative(Lpq(2, 0.5; Lc = diff_operator(nf, 1; h = Δf))))

# Known noise covariance, posterior covariance and credible intervals
sol = solve(prob, Bayesian(Lq(1.0)); R = σ², precision = true)
lo, up = credible_interval(sol; level = 0.95)

sol.u     # reconstructed field
sol.λ     # regularization parameter(s)
sol.hyper # other estimated quantities (τn, τs, q for the Bayesian formulation)

# Visualization
using CairoMakie
sol = solve(prob, Multiplicative(Lq(1.0)); trace = true)
solutionplot(sol; coords = x)
convergenceplot(sol)
```

## License

MIT licensed

Copyright (C) 2026 Mathieu AUCEJO (maucejo)
