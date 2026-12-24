#import "/.calepin/calepin.typ" as calepin
#import "/_lib/ui.typ": *
#show: math-html

#set document(title: [Release notes])
#metadata((description: "Changes between the versions of SourceEstimation.jl.")) <website-metadata>

#title()

This page lists the changes between the versions of `SourceEstimation.jl`. The package follows #link("https://semver.org")[semantic versioning]: before version 1.0, minor versions may contain breaking changes, which are always mentioned here.

= v0.6.0

== Changes of convention

- The regularization parameter is always the ratio of the precisions of the prior and of the noise, $lambda = tau_s slash tau_n$, and the precision of the equivalent Gaussian prior is $tau_n lambda bold(W) = tau_s bold(W)$. The difference between real and complex data is included in the weights: $abs(v)^(q-2)$ for real data, $q/2 abs(v)^(q-2)$ for complex data. The weights of an `ARD` prior are equal to 1.
- Nothing changes for complex data, for quadratic terms and for the Bayesian formulation, except the weights returned.
- For *real data* and $q eq.not 2$, the additive formulation is now $1/2 norm(bold(y) - bold(H u))^2 + lambda / q norm(bold(L u))_q^q$. *A fixed $lambda$ must be multiplied by $q slash 2$* to give the same solution as before. With a parameter choice rule or a multiplicative formulation, the solution is unchanged and `sol.λ` is multiplied by $q slash 2$, except when a single parameter is shared by groups of different exponents: their relative weights change, and so does the solution.

= v0.5.0

== Improvements

- Visualization functions, provided by the Makie extension (see the #link("../tutorials/visualization.html")[tutorial]): solutions of any nature (`solutionplot`), choice of the regularization parameter (`lcurveplot`, `criterionplot`), filter factors (`filterplot`), convergence of the iterative algorithms (`convergenceplot`) and of the Markov chains (`chainplot`), prior distribution at the solution (`priorplot`).
- `solve`: the keyword `trace = true` records the residual, the regularization terms and the parameters at each iteration in `sol.trace` (`SolverTrace`).
- The weights of the last iteration are returned in `sol.weights` (`SolverWeights`), and `prior_precision` gives the precision of the equivalent Gaussian prior of the unknown.
- `parameter_analysis`, `filter_analysis` and `prior_analysis`: criteria of the parameter choice rules as functions of $lambda$, filter factors with the effective number of parameters of a solution, and prior distribution at the solution, without Makie.

= v0.4.0

== Improvements

- New rules for the choice of the regularization parameter (see the #link("../theory/regularization.html#parameter-choice")[theory page]): U-curve (`UCurve`), Regińska's criterion (`Reginska`), Bayesian L-curve (`BayesianLCurve`, with the criteria `MarginalMAP`, `MaximumCurvature`, `MinimumSpeed`, `MaximumAngularSpeed` and the hyperpriors `GammaPrior`, `InverseGammaPrior`, `SquareRootPrior`), Morozov discrepancy principle (`Discrepancy`) and unbiased predictive risk estimator (`UPRE`) for a known noise covariance `R`, S-curve (`SCurve`) for a known level of the solution.
- `solve` displays a warning when the rule has no solution; `sol.hyper.rule_satisfied` gives the status of each sample.

= v0.3.0

== Improvements

- `solve`: the keyword `init` accepts a solution already computed (`InverseSolution`) for all the algorithms, `IR`, `MAP` and the relevance vector regression included, and not only for `Gibbs`.

= v0.2.1

== Corrections

- `Gibbs` with `Lq` priors: the hyperpriors of the precisions are $p(tau_s) prop 1 slash tau_s$ and $p(tau_n) prop 1 slash tau_n$ instead of flat ones, so that the estimated shapes no longer depend on the unit of the unknown. In version 0.2.0, the flat hyperprior in normalized units favored small shapes, which degraded the reconstruction of distributed sources (see the #link("../theory/bayesian.html#hybrid-gibbs-sampler")[theory page]). The hyperprior of the shapes is $p(q) prop e^(-q)$ instead of an almost flat one: it limits the weight of the distributed shapes for sparse sources. The draws change; the MAP does not: its updates are now written as modes with respect to the logarithm of the precisions, with the same hyperpriors as the sampler. The #link("../theory/bayesian.html#hyperpriors")[theory page] lists all the hyperpriors and the reasons for these choices.
- Bayesian formulations: the rate $b$ of the hyperpriors of the precisions is $10^(-10)$ times the mean power of the data instead of $10^(-18)$, the convention of StructuralVibration.jl. The results only change for almost noiseless data (signal-to-noise ratio of about 100 dB and more), for which the MAP converges faster, and for the posterior variance of the null components with the `ARD` prior, which is negligible but larger.
- `Gibbs`: a diverging trajectory of the shape update is rejected; it could stop the sampler with a `DomainError`.

= v0.2.0

This version corrects two rules for the choice of the regularization parameter. The results obtained with the default options change.

== Breaking changes

- `LCurve`: the curvature had the wrong sign and a non-homogeneous denominator, so that the selected parameter was not the corner of the L-curve and depended on the units. The rule is the default of `Additive` and of the initialization of `Bayesian`: the reconstructions obtained with these defaults change (see the #link("../theory/regularization.html#parameter-choice")[theory page] for the formula). To keep a previous result, give the value of the parameter explicitly, `Additive(prior; λ = value)`.
- `BayesEstimator`: the functional now includes all the data; it ignored those outside the range of $bold(H)$, so that the parameter selected for over-determined problems changes.
- Bayesian problems are solved in normalized units: the reconstruction no longer depends on the units of the data and of the operator (see the #link("../theory/bayesian.html#normalized-units")[theory page], which also describes the influence of the starting point). The default starting point of `Bayesian(ARD())` is defined in these units; to start from a given value, use `init`.
- `solve` throws an `ArgumentError` when the algorithm does not solve the formulation, and when the data are equal to zero with the `Multiplicative` and `Bayesian` formulations.

== Improvements

- `solve` displays a warning when an iterative algorithm stops before convergence, and when `precision = true` is requested with the `Gibbs` sampler, whose uncertainties come from the draws.
- Smoothing along the samples (`Lc`) accepted for sparse operators.
- Faster `Gibbs` sampler (factorizations reused between the steps) and faster assembly of the sparse problems.

= v0.1.0

#badges(
  badge[first release],
  // badge(color: julia.purple)[unregistered],
)

First public version of the package. It gathers, behind a single interface `solve(problem, formulation, algorithm)`, the methods developed in the papers listed in the #link("../theory/references.html")[bibliography].

== Problems

- `InverseProblem` for single-frequency, space–frequency (vector of FRF matrices or 3D array), space–time (block convolution matrix) and assembled (sparse) problems.
- Real and complex data; known noise covariance (`σ² * I`, vector or matrix of variances, one variance per measurement point, or full covariance of correlated measurement channels, common or one per frequency), handled by whitening with its Cholesky factor.
- Data preparation: `convolution_matrix` assembles the block convolution matrix of a space–time problem from sampled impulse responses or from a discrete-time state-space model `(A, B, C, D)`, including models whose input enters at two consecutive time steps (`B = (Bp, Bm)`, time integration schemes such as the generalized-α method); with StructuralVibration.jl loaded, directly from a `DiscreteStateSpace` (package extension); `noise_variance` gives the variance of a noise added at a given signal-to-noise ratio, to be passed as `R`.

== Regularization

- Regularization terms `Lq` ($0 < q <= 2$), mixed norms `Lpq` and automatic relevance determination prior `ARD` (Bayesian formulation), with an operator `L` on the rows and, for `Lpq`, an operator `Lc` on the columns (frequencies or time steps).
- Region-wise regularization `Groups`, with one smoothing operator per group.
- Finite-difference operators: `fd_weights`, `diff_operator` (1D grids and structured 2D/3D point clouds), `space_sample_operator`, `sample_rows`.
- Formulations: `Additive` (generalized Tikhonov, multi-parameter), `Multiplicative` (OMR, MPMR with `multiparameter = true`) and `Bayesian` (hierarchical model, each hyperparameter `Estimated()` or fixed; estimated shapes within `shape_bounds`, `(0.05, 2.0)` by default as in MSSP 2019).
- Parameter choice rules `LCurve`, `GCV`, `BayesEstimator`, computed on the SVD or GSVD of the weighted problem and refined by Brent's method; initialization rules `Heuristic` and `LambdaMax`.

== Algorithms

- `IR`: iteratively reweighted algorithm of the additive and multiplicative formulations; a single linear solve for quadratic additive problems.
- `MAP`: optimal Bayesian regularization; relevance vector regression with the ARD prior, `Bayesian(ARD())`.
- `Gibbs`: full Bayesian inference of the Bayesian formulation, hybrid Gibbs sampler with Hamiltonian Monte Carlo updates of the shapes (`Lq` priors) or exact Gibbs sampler (`ARD` prior); option `u_step = ScaleMixture()`: exact draws of `u` for `0 < q ≤ 2`, fixed or estimated shapes (Gaussian scale mixture of the generalized Gaussian prior, exponentially tilted stable latent variables), the default `ModeApproximation()` keeping the Gaussian approximation of the paper; with `ScaleMixture()`, the shape and the signal precision of each group are drawn jointly (`τs` integrated out of the shape step) and scale moves of `(u_g, τs_g)` are added; several chains in parallel (`nchains = 4` by default) from over-dispersed starting points or one `init` per chain; posterior median of the pooled draws, Markov chains in `sol.posterior`; rank-normalized split R̂ (convergence criterion `R̂ < 1.01`), bulk effective sample sizes and Geweke z-scores, with a warning when the chains have not converged.
- Linear solvers selected by dispatch: normal equations, Woodbury identity in the underdetermined regime (also on the standard form $H L^(-1)$), sparse Cholesky (CHOLMOD) for assembled problems, multithreaded frequency-by-frequency or block-wise resolution.

== Uncertainty quantification

- `solve(...; precision = true)` returns the posterior precision (rather than the covariance, which is never formed) and the posterior model.
- Hyperparameters of the additive and multiplicative formulations: noise precision $tau_n = 1$ when `R` is given, otherwise the most probable value for the chosen regularization parameter (`sol.hyper.τn`), so that their uncertainty does not require a known noise covariance; signal precisions deduced from $lambda_g$ with the real or complex Bayesian model (`sol.hyper.τs`).
- `posterior_std`, `posterior_covariance` (marginal blocks or full covariance), `posterior_samples` (Cholesky factor or perturbation–optimization), `credible_interval`; for the `Gibbs` sampler, the same functions use the draws of the chain.

== Documentation

- This website: getting started, six tutorials, the theory of the methods with their references, and the API reference generated from the docstrings.
