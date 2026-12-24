// GENERATED FILE — do not edit by hand. Source: the docstrings of SourceEstimation.jl.
// Regenerate with `julia --project=. _lib/make_api.jl` (from docs/).
#import "/.calepin/calepin.typ" as calepin
#import "/_lib/ui.typ": *
#show: math-html

#set document(title: [API reference])
#metadata((description: "Reference of the public API of SourceEstimation.jl, generated from the docstrings.")) <website-metadata>

#title()

This page documents the public API of SourceEstimation.jl. It is generated from the docstrings of the exported symbols (version 0.6.0). Everything boils down to one verb, #link(<api-solve>)[`solve`], applied to a problem, a regularization formulation and, optionally, an algorithm:

```julia
#| eval: false
prob = InverseProblem(H, y)                         # what to solve
reg  = Multiplicative(Groups(r1 => Lq(0.5),         # how to regularize
                             r2 => Lq(2.0; L = D)))
sol  = solve(prob, reg)                             # default algorithm
sol.u                                               # reconstructed field
```

#calepin.elements.callout(kind: "note")[
Internal functions are not part of the public API and may change without notice. Access them with the `SourceEstimation.` prefix at your own risk.
]

= Index

#table(
  columns: (auto, auto, auto, 1fr),
  align: left,
  table.header([*Name*], [*Kind*], [*Section*], [*Summary*]),
  [#link(<api-InverseProblem>)[`InverseProblem`]], [type], [Problem], [Linear inverse problem `y = H u + n`.],
  [#link(<api-convolution_matrix>)[`convolution_matrix`]], [function], [Data preparation], [Block lower-triangular (Toeplitz) convolution matrix of a space–time problem, built from sampled impulse responses.],
  [#link(<api-noise_variance>)[`noise_variance`]], [function], [Data preparation], [Variance of a white noise added to the noise-free signal `x` with a signal-to-noise ratio of `snr_dB` decibels:],
  [#link(<api-Lq>)[`Lq`]], [type], [Regularization terms], [`ℓq` (quasi-)norm regularization term `R(u) = ‖L u‖_q^q = Σᵢ |(L u)ᵢ|^q` - equivalently, a generalized Gaussian prior of shape `q` (Aucejo, JSV 2014).],
  [#link(<api-Lpq>)[`Lpq`]], [type], [Regularization terms], [Mixed `ℓp,q` regularization term for matrix unknowns (rows = reconstruction points, columns = frequencies or time samples):],
  [#link(<api-ARD>)[`ARD`]], [type], [Regularization terms], [Automatic Relevance Determination prior of the #link(<api-Bayesian>)[`Bayesian`] formulation: one zero-mean Gaussian prior per component of `v = L u`, each with its own precision `τ_i` estimated from the data.],
  [#link(<api-Groups>)[`Groups`]], [type], [Regularization terms], [Group (region-wise) regularization, or local priors (Aucejo & De Smet, MSSP 2016), `R(u) = Σ_g R_g(L_g u_g)`, where `u_g` gathers the rows `rows_g` of the unknown and `L_g` is the operator `L` of `term_g`.],
  [#link(<api-fd_weights>)[`fd_weights`]], [function], [Smoothing operators], [Finite-difference weights on a uniform grid (port of `ufdwt`, G. von Winckel).],
  [#link(<api-diff_operator>)[`diff_operator`]], [function], [Smoothing operators], [Finite-difference operator of a 1D uniform grid of `n` points (port of `Dx_1D`).],
  [#link(<api-space_sample_operator>)[`space_sample_operator`]], [function], [Smoothing operators], [Operator of a vectorized space–frequency or space–time problem, acting on `u = vec(U)` (`U`: `nu × ns`, rows = reconstruction points, columns = frequencies or time samples):],
  [#link(<api-sample_rows>)[`sample_rows`]], [function], [Smoothing operators], [Indices, in a vectorized problem `u = vec(U)` (`U`: `nu × ns`), of the points `rows` at all the frequencies or time samples (port of `define_group_mixed`).],
  [#link(<api-Additive>)[`Additive`]], [type], [Formulations], [Additive regularization],
  [#link(<api-Multiplicative>)[`Multiplicative`]], [type], [Formulations], [Multiplicative regularization (Aucejo & De Smet, MSSP 2017, 2018) — no regularization parameter to tune beforehand:],
  [#link(<api-Bayesian>)[`Bayesian`]], [type], [Formulations], [Hierarchical Bayesian formulation (Aucejo & De Smet, MSSP 2016, 2019): normal likelihood of covariance `R/τn` (`R`: noise covariance given to #link(<api-solve>)[`solve`]) and, for each group, a generalized Gaussian prior on `L_g u_g` with shape `q_g` and precision `τs_g`:],
  [#link(<api-Estimated>)[`Estimated`]], [type], [Formulations], [Marks a hyperparameter of the #link(<api-Bayesian>)[`Bayesian`] formulation as optimized jointly with the solution (MAP of its full conditional distribution).],
  [#link(<api-Fixed>)[`Fixed`]], [type], [Formulations], [Keeps the shape parameters `q_g` of the #link(<api-Bayesian>)[`Bayesian`] formulation at the values given in the prior (`Lq(q_g)`).],
  [#link(<api-LCurve>)[`LCurve`]], [type], [Parameter choice rules], [L-curve principle (Hansen & O'Leary, SIAM J. Sci. Comput. 1993): the parameter at the corner of the L-curve `(log ‖y - Hu‖, log ‖Lu‖)`, i.e.],
  [#link(<api-GCV>)[`GCV`]], [type], [Parameter choice rules], [Generalized Cross Validation (Golub, Heath & Wahba, Technometrics 1979).],
  [#link(<api-BayesEstimator>)[`BayesEstimator`]], [type], [Parameter choice rules], [Bayesian estimator: the parameter maximizing the marginal posterior of the regularization parameter (minimum of the functional `J_MAP`, Pereira et al., Appl. Acoust. 2015).],
  [#link(<api-UCurve>)[`UCurve`]], [type], [Parameter choice rules], [U-curve (Krawczyk-Stańdo & Rudnicki, Int. J. Appl. Math. Comput. Sci. 2007): the parameter at the interior minimum of `U(λ) = 1/‖y - Hu‖² + 1/(γ₁² ‖Lu‖²)`, `γ₁` being the largest (generalized) singular value of `(H, L)`.],
  [#link(<api-Reginska>)[`Reginska`]], [type], [Parameter choice rules], [Regińska's criterion (SIAM J. Sci. Comput. 1996): the parameter at the interior minimum of `‖y - Hu‖² ‖Lu‖^(2μ)`, i.e.],
  [#link(<api-BayesianLCurve>)[`BayesianLCurve`]], [type], [Parameter choice rules], [Bayesian L-curve (Antoni, Idier & Bourguignon, Inverse Problems 2023).],
  [#link(<api-Discrepancy>)[`Discrepancy`]], [type], [Parameter choice rules], [Morozov discrepancy principle: the largest parameter for which the residual does not exceed the noise level, `‖y - Hu‖² ≤ τ² E‖n‖²` (Bauer & Lukas, Math. Comput. Simul. 2011).],
  [#link(<api-UPRE>)[`UPRE`]], [type], [Parameter choice rules], [Unbiased Predictive Risk Estimator: the parameter minimizing an unbiased estimate of the predictive risk `E‖H(u - u_true)‖² / m` (Lin & Wohlberg, SSIAI 2008).],
  [#link(<api-SCurve>)[`SCurve`]], [type], [Parameter choice rules], [S-curve (Kolehmainen et al., Inverse Problems 2012; Hämäläinen et al., SIAM J. Sci. Comput. 2013): the parameter for which the regularization term of the solution is equal to a level known a priori, `R(L u) = level`, e.g.],
  [#link(<api-Heuristic>)[`Heuristic`]], [type], [Parameter choice rules], [Heuristic initial value of the regularization parameter (Aucejo & De Smet, MSSP 2017): the geometric mean of the extreme admissible values derived from the (generalized) singular values of `(H, L)`.],
  [#link(<api-LambdaMax>)[`LambdaMax`]], [type], [Parameter choice rules], [Initial regularization parameter `λ = ‖2 Hᴴ y‖∞` (whitened `H` and `y`): the smallest value for which the ℓ1-regularized solution of a complex problem is zero, i.e.],
  [#link(<api-MarginalMAP>)[`MarginalMAP`]], [type], [Bayesian L-curve], [Interior minimum of the sum `J₁ = ζ + η` of the two branches of the Bayesian L-curve: most probable solution, the noise and prior precisions being integrated out (Antoni et al., 2023, Eq. (26)).],
  [#link(<api-MaximumCurvature>)[`MaximumCurvature`]], [type], [Bayesian L-curve], [Maximum of the signed curvature `κ` of the Bayesian L-curve (Antoni et al., 2023, Eq. (6)).],
  [#link(<api-MinimumSpeed>)[`MinimumSpeed`]], [type], [Bayesian L-curve], [Interior minimum of the squared speed `J₂ = ζ′² + η′²` on the Bayesian L-curve, the curve parameter being `log λ` (Antoni et al., 2023, Eq. (48)): the solution is then the least sensitive to `λ`.],
  [#link(<api-MaximumAngularSpeed>)[`MaximumAngularSpeed`]], [type], [Bayesian L-curve], [Maximum of the angular speed `J₃ = (ζ′η″ - ζ″η′) / (ζ′² + η′²)` of the normal to the Bayesian L-curve, the curve parameter being `log λ` (Antoni et al., 2023, Eq. (52)): the parameter is then the least sensitive to the relative weight of the two branches.],
  [#link(<api-GammaPrior>)[`GammaPrior`]], [type], [Bayesian L-curve], [Gamma hyperpriors `p(τ) ∝ τ^(α-1) exp(-βτ)` of the precisions of the Bayesian L-curve (Antoni et al., 2023, Eq. (55)).],
  [#link(<api-InverseGammaPrior>)[`InverseGammaPrior`]], [type], [Bayesian L-curve], [Inverse Gamma hyperpriors `p(τ) ∝ τ^(-α-1) exp(-β/τ)` of the precisions of the Bayesian L-curve (Antoni et al., 2023, Eq. (64)).],
  [#link(<api-SquareRootPrior>)[`SquareRootPrior`]], [type], [Bayesian L-curve], [Square-root L-curve `(√(m τn) ‖y - Hu‖, √(K τs) ‖Lu‖)`: inverse Gamma hyperpriors built from guess values of the precisions (Antoni et al., 2023, Eq. (66)).],
  [#link(<api-IR>)[`IR`]], [type], [Algorithms], [Iteratively Reweighted algorithm derived from the direct application of the first-order optimality condition (Aucejo & De Smet, JSV 2020; MSSP 2020).],
  [#link(<api-MAP>)[`MAP`]], [type], [Algorithms], [Maximum a posteriori estimate of the hierarchical Bayesian model — optimal Bayesian regularization (Aucejo & De Smet, MSSP 2019).],
  [#link(<api-Gibbs>)[`Gibbs`]], [type], [Algorithms], [Full Bayesian inference of the hierarchical model of #link(<api-Bayesian>)[`Bayesian`] (Aucejo & De Smet, MSSP 2018).],
  [#link(<api-ModeApproximation>)[`ModeApproximation`]], [type], [Algorithms], [Draw of `u` in the #link(<api-Gibbs>)[`Gibbs`] sampler as in Aucejo & De Smet (MSSP 2018, Eqs. (34)–(36)), default: Gaussian approximation of its full conditional at its mode, computed by the IR algorithm, with the precision `τn (Hᴴ H + Lᴴ D L)` of the last IR solve.],
  [#link(<api-ScaleMixture>)[`ScaleMixture`]], [type], [Algorithms], [Exact draw of `u` in the #link(<api-Gibbs>)[`Gibbs`] sampler, by data augmentation.],
  [#link(<api-solve>)[`solve`]], [function], [Resolution], [Solve the inverse problem `prob` with the given regularization `formulation`.],
  [#link(<api-InverseSolution>)[`InverseSolution`]], [type], [Resolution], [Result of #link(<api-solve>)[`solve`].],
  [#link(<api-SolverWeights>)[`SolverWeights`]], [type], [Resolution], [Weights of the last iteration of an algorithm (field `weights` of the #link(<api-InverseSolution>)[`InverseSolution`]).],
  [#link(<api-SolverTrace>)[`SolverTrace`]], [type], [Resolution], [Quantities recorded at each iteration of an algorithm when `solve` is called with `trace = true` (field `trace` of the #link(<api-InverseSolution>)[`InverseSolution`]).],
  [#link(<api-posterior_std>)[`posterior_std`]], [function], [Uncertainty quantification], [Posterior standard deviation of each entry of the solution: square root of the diagonal of the posterior covariance `Τ⁻¹`, obtained from its diagonal blocks (block solves, see #link(<api-posterior_covariance>)[`posterior_covariance`]) — `Τ⁻¹` is never formed.],
  [#link(<api-posterior_covariance>)[`posterior_covariance`]], [function], [Uncertainty quantification], [Posterior covariance `Τ⁻¹` of the solution, computed from the factorization of the precision.],
  [#link(<api-posterior_samples>)[`posterior_samples`]], [function], [Uncertainty quantification], [For the full Bayesian inference (#link(<api-Gibbs>)[`Gibbs`]), the samples are the draws of the Markov chain (after burn-in): all of them by default, or `nsamples` evenly spaced draws.],
  [#link(<api-credible_interval>)[`credible_interval`]], [function], [Uncertainty quantification], [Bayesian credible interval of each entry of the solution, estimated by sampling the posterior (#link(<api-posterior_samples>)[`posterior_samples`]): empirical quantiles `(1 - level)/2` and `(1 + level)/2` of the samples, entry by entry.],
  [#link(<api-ill_posedness>)[`ill_posedness`]], [function], [Ill-posedness], [Indicators of the ill-posedness of the linear inverse problem `y = H u + n`, computed from the singular value decomposition `H = Σᵢ σᵢ vᵢ wᵢᴴ` and the Fourier coefficients of the data `βᵢ = |vᵢᴴ y|`, whose least-squares solution reads `u_LS = Σᵢ (vᵢᴴ y / σᵢ) wᵢ`.],
  [#link(<api-IllPosedness>)[`IllPosedness`]], [type], [Ill-posedness], [Result of #link(<api-ill_posedness>)[`ill_posedness`] for one linear system `y = H u + n` (the whitened one when the noise covariance is given).],
  [#link(<api-solutionplot>)[`solutionplot`]], [function], [Visualization], [Display one or several solutions.],
  [#link(<api-solutionplot-bang>)[`solutionplot!`]], [function], [Visualization], [Draw solutions (see #link(<api-solutionplot>)[`solutionplot`]) in an existing Makie `Axis` (`Axis3` for points of the space): a single component, a single point, and a single solution for a map or a cloud of points.],
  [#link(<api-lcurveplot>)[`lcurveplot`]], [function], [Visualization], [L-curve of an inverse problem: solution norm `‖W^{1/2} L u‖²` against the residual `‖y - Hu‖²` for all the values of the regularization parameter, on logarithmic scales, with one marker per parameter choice rule and a circle on the solution given.],
  [#link(<api-lcurveplot-bang>)[`lcurveplot!`]], [function], [Visualization], [Draw the L-curve (see #link(<api-lcurveplot>)[`lcurveplot`]) in an existing Makie `Axis`; its scales are set to `log10`.],
  [#link(<api-criterionplot>)[`criterionplot`]], [function], [Visualization], [Criterion of the parameter choice rules as a function of `λ`, one panel per rule: curve of the criterion with its natural sign (a curvature is maximized), selected parameter (dashed vertical line), level to be reached for `Discrepancy` and `SCurve` (dashed horizontal line) and parameter of the solution given (dotted vertical line).],
  [#link(<api-filterplot>)[`filterplot`]], [function], [Visualization], [Filter factors of a solution against the index of the (generalized) singular components: 1 for a component of the data kept by the regularization, 0 for a component filtered out.],
  [#link(<api-filterplot-bang>)[`filterplot!`]], [function], [Visualization], [Draw the filter factors of a solution (see #link(<api-filterplot>)[`filterplot`]) in an existing Makie `Axis`.],
  [#link(<api-convergenceplot>)[`convergenceplot`]], [function], [Visualization], [Convergence of an iterative algorithm: stopping criterion (relative variation of `u`) at each iteration and, if the solution was obtained with `trace = true`, residual, regularization terms, regularization parameters and, for the Bayesian formulation, precisions `τn` (when it is estimated) and `τs` and shape parameters `q`, one curve per group.],
  [#link(<api-chainplot>)[`chainplot`]], [function], [Visualization], [Markov chains of the hyperparameters sampled by the #link(<api-Gibbs>)[`Gibbs`] algorithm: draws of each chain (left) and corresponding marginal densities (right), one row per hyperparameter.],
  [#link(<api-priorplot>)[`priorplot`]], [function], [Visualization], [Prior distribution of the components `v` of `L u` at the solution, one row per group (see #link(<api-prior_analysis>)[`prior_analysis`]):],
  [#link(<api-picardplot>)[`picardplot`]], [function], [Visualization], [Picard plot of an inverse problem: singular values `σᵢ` of the (whitened) operator, Fourier coefficients of the data `βᵢ = |vᵢᴴ y|` and ratio `β̄ᵢ / σᵢ` of the smoothed coefficients to the singular values (field `βm` of the analysis), against the index `i` (integer ticks), on a logarithmic scale, with the noise level `η` (dashed line) and the Picard index (dotted line).],
  [#link(<api-picardplot-bang>)[`picardplot!`]], [function], [Visualization], [Draw the Picard plot of `ip` (see #link(<api-picardplot>)[`picardplot`]) in an existing Makie `Axis`; its `y` scale is set to `log10` if it is not already logarithmic.],
  [#link(<api-parameter_analysis>)[`parameter_analysis`]], [function], [Analysis of the regularization], [Residual, solution norm and criteria of the parameter choice rules as functions of the regularization parameter `λ`, and parameters selected by the rules.],
  [#link(<api-ParameterAnalysis>)[`ParameterAnalysis`]], [type], [Analysis of the regularization], [Result of #link(<api-parameter_analysis>)[`parameter_analysis`].],
  [#link(<api-RuleAnalysis>)[`RuleAnalysis`]], [type], [Analysis of the regularization], [Criterion of a parameter choice rule as a function of `λ` (field `rules` of a #link(<api-ParameterAnalysis>)[`ParameterAnalysis`]).],
  [#link(<api-filter_analysis>)[`filter_analysis`]], [function], [Analysis of the regularization], [Filter factors of a solution: part of each (generalized) singular component of the data kept by the regularization.],
  [#link(<api-FilterAnalysis>)[`FilterAnalysis`]], [type], [Analysis of the regularization], [Result of #link(<api-filter_analysis>)[`filter_analysis`].],
  [#link(<api-prior_analysis>)[`prior_analysis`]], [function], [Analysis of the regularization], [Prior distribution of the components `v` of `L u` at the solution: parameters of the generalized Gaussian law of each group, `p(v) ∝ exp(-φ τs |v|^q)` (`φ = 1/q` for real data, 1 for complex data), and standard deviations of the equivalent Gaussian law of each component, defined by the weights of the last iteration.],
  [#link(<api-PriorAnalysis>)[`PriorAnalysis`]], [type], [Analysis of the regularization], [Result of #link(<api-prior_analysis>)[`prior_analysis`].],
  [#link(<api-prior_precision>)[`prior_precision`]], [function], [Analysis of the regularization], [Precision (inverse covariance) `τn Lᴴ D L` of the equivalent Gaussian prior of the unknown at the solution, `D` being the weights of the last iteration (#link(<api-SolverWeights>)[`SolverWeights`]).],
  [#link(<api-relative_error>)[`relative_error`]], [function], [Performance indicators], [Relative error (trueness, in the sense of ISO 5725) of the reconstruction `u` with respect to the reference `uref`, in percent:],
  [#link(<api-correlation>)[`correlation`]], [function], [Performance indicators], [Correlation (cosine similarity of shape) between the reconstruction `u` and the reference `uref`, in percent:],
  [#link(<api-precision_metric>)[`precision_metric`]], [function], [Performance indicators], [Precision of the estimate, in the sense of ISO 5725 (spread of the estimate, not to be confused with the precision matrix `Τ`): root mean posterior variance of the `n` unknowns,],
  [#link(<api-accuracy_metric>)[`accuracy_metric`]], [function], [Performance indicators], [Accuracy of the estimate, in the sense of ISO 5725 (trueness and precision combined): root mean squared error, per unknown, of the posterior distribution `N(u, Σ)` with respect to the reference,],
  [#link(<api-performance_ratio>)[`performance_ratio`]], [function], [Performance indicators], [Overall performance of several methods compared on several indicators: geometric mean, over the indicators, of the ratio between the indicator of each method and the best one,],
)

= Problem

Definition of the inverse problem `y = H u + n`.

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `InverseProblem` <api-InverseProblem>

#el("span", class: "se-api-kind se-api-kind-type")[Type]
]

```julia
#| eval: false
InverseProblem(H, y)
```

Linear inverse problem `y = H u + n`. The layout of the unknown depends on the types of `H` and `y`:

#table(
  columns: 4,
  align: left,
  table.header([*`H`*], [*`y`*], [*unknown `u`*], [*use case*]),
  [`AbstractMatrix` (`ny × nu`)], [`AbstractVector`], [vector (`nu`)], [one frequency],
  [`AbstractVector` of `ny × nu` matrices], [`AbstractMatrix` (`ny × nf`)], [matrix `(nu × nf)`], [space–frequency],
  [`AbstractArray{T,3}` (`ny × nu × nf`)], [`AbstractMatrix` (`ny × nf`)], [matrix `(nu × nf)`], [space–frequency],
  [`AbstractMatrix` (`ny·nt × nu·nt`)], [`AbstractMatrix` (`ny × nt`)], [matrix `(nu × nt)`], [space–time],
  [`AbstractSparseMatrix`], [`AbstractVector` or `AbstractMatrix`], [as above], [assembled problem (e.g. vectorized space–frequency problem with coupled frequencies)],
)

Rows of the unknown always correspond to reconstruction points, so that #link(<api-Groups>)[`Groups`], smoothing operators and mixed norms #link(<api-Lpq>)[`Lpq`] have the same meaning whatever the domain.

*Inputs*

- `H` - `AbstractMatrix`, `AbstractVector{<:AbstractMatrix}` or `AbstractArray{T,3}`: forward operator (transfer functions or convolution matrix)
- `y` - `AbstractVector` or `AbstractMatrix`: measured data

*Outputs*

- `prob` - `InverseProblem`: the inverse problem, to be passed to #link(<api-solve>)[`solve`]

*Example*

```julia
#| eval: false
H, y = randn(20, 30), randn(20) # one frequency: u is a vector of 30 entries
prob = InverseProblem(H, y)

Hs = [randn(ComplexF64, 20, 30) for _ in 1:50] # space–frequency: one FRF matrix per frequency
Y = randn(ComplexF64, 20, 50)
prob = InverseProblem(Hs, Y) # u is a 30 × 50 matrix
```

]

= Data preparation

Helpers to set up a problem from impulse responses or a state-space model, and to model the measurement noise.

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `convolution_matrix` <api-convolution_matrix>

#el("span", class: "se-api-kind se-api-kind-function")[Function]
]

```julia
#| eval: false
convolution_matrix(h, Δt)
```

Block lower-triangular (Toeplitz) convolution matrix of a space–time problem, built from sampled impulse responses. With `nt` time steps `t_k = (k - 1) Δt`, the discrete convolution reads

```
y(t_k) = Σ_{l ≤ k} h(t_k - t_l) u(t_l) Δt
```

so that `vec(Y) = H vec(U)`, where `Y` is the `ny × nt` matrix of the responses and `U` the `nu × nt` matrix of the sources (rows = points, columns = time steps). `InverseProblem(H, Y)` then defines a space–time problem whose unknown is a `nu × nt` matrix.

The impulse responses may come from any model (modal, finite elements) or from measurements; the first time sample must correspond to `t = 0`.

*Inputs*

- `h` - `AbstractArray{<:Number, 3}` or `AbstractVector{<:Number}`: impulse responses, `h[i, j, k]` being the response of point `i` to a unit impulse at point `j`, sampled at `t_k`, of size `ny × nu × nt` (a vector of length `nt` for a single input and a single output)
- `Δt` - `Real`: time step

*Outputs*

- `H` - `Matrix`: convolution matrix, of size `(ny nt) × (nu nt)`

*Example*

```julia
#| eval: false
# Modal impulse responses h(t) = Σₙ ϕm,ₙ ϕr,ₙᵀ hₙ(t) (unit modal masses), hₙ sampled on t
h = stack(ϕm * Diagonal([hn[k] for hn in hmodes]) * transpose(ϕr) for k in eachindex(t))
H = convolution_matrix(h, step(t))
prob = InverseProblem(H, Y)          # Y: ny × nt measurements
```

#html.elem("hr", attrs: (class: "se-api-sep"))

```julia
#| eval: false
convolution_matrix(A, B, C, D, nt)
convolution_matrix(A, B, C, nt)
convolution_matrix(dss::DiscreteStateSpace, C, D, nt)
convolution_matrix(dss::DiscreteStateSpace, C, nt)
```

Block lower-triangular (Toeplitz) convolution matrix of a space–time problem, built from the discrete-time state-space model

```
x_{k+1} = A x_k + B u_k
y_k     = C x_k + D u_k
```

over the `nt` time steps `t_1, …, t_nt` following an initial time `t_0` at which the state and the input vanish (`x_0 = 0`, `u_0 = 0`, as in MSSP 2019, Eq. (20)). Its blocks are the Markov parameters of the model: `D` on the diagonal and `C A^(m-1) B` on the `m`-th block subdiagonal, so that `vec(Y) = H vec(U)` with `Y` the `ny × nt` matrix of the outputs and `U` the `nu × nt` matrix of the inputs. The time step is contained in the discretization of the model: unlike the method on impulse responses, the blocks are not multiplied by `Δt`. A continuous-time model must be discretized first (zero-order hold, time integration scheme, …).

Some discretizations give models in which the input enters at two consecutive time steps, e.g. a first-order hold (FOH) or a time integration scheme (Newmark, generalized-α, …):

```
x_{k+1} = A x_k + Bp u_{k+1} + Bm u_k
y_k     = C x_k + D u_k
```

They are handled by passing `B = (Bp, Bm)`, with or without `D`: with `z_k = x_k - Bp u_k`, the model is the standard one with the input matrix `A Bp + Bm` and the feedthrough `D + C Bp`. The blocks are therefore `D + C Bp` on the diagonal and `C A^(m-1) (A Bp + Bm)` on the `m`-th block subdiagonal (MSSP 2019, Eqs. (17)–(20), where `Bp`, `Bm` and `C` are denoted `B⁺`, `B⁻` and `O`, and `D = 0`).

With StructuralVibration.jl loaded, the discrete-time model may also be given as a `DiscreteStateSpace` (built with `c2d` or `ss_model`/`ss_modal_model`), whose state equation `z_{k+1} = Ad z_k + Bd u_k + Bdp u_{k+1}` gives `A = Ad` and `B = (Bdp, Bd)`. The time step of a problem solved by StructuralVibration.jl from a zero initial state is `t_0` (first column of the force matrix, which must vanish): the measurements are the columns `2:end` of its solution.

For non-zero initial conditions (`x_0`, `u_0`), the free response of the model must be subtracted from the measurements before the inversion (MSSP 2019, Eq. (20)).

*Inputs*

- `A` - `AbstractMatrix`: state matrix, `n × n`
- `dss` - `DiscreteStateSpace`: discrete-time model of StructuralVibration.jl (in place of `A` and `B`)
- `B` - `AbstractMatrix` or `Tuple{AbstractMatrix, AbstractMatrix}`: input matrix `n × nu`, or input matrices `(Bp, Bm)` of the inputs at the steps `k + 1` and `k`, both `n × nu`
- `C` - `AbstractMatrix`: output (observation) matrix, `ny × n`
- `D` - `AbstractMatrix`: feedthrough matrix, `ny × nu` (zero when omitted)
- `nt` - `Integer`: number of time steps

*Outputs*

- `H` - `Matrix`: convolution matrix, of size `(ny nt) × (nu nt)`

*Example*

```julia
#| eval: false
H = convolution_matrix(A, B, C, D, nt)          # x_{k+1} = A x_k + B u_k, y_k = C x_k + D u_k
H = convolution_matrix(A, (Bp, Bm), C, nt)      # generalized-α, y_k = C x_k (MSSP 2019)
H = convolution_matrix(A, (Bp, Bm), C, D, nt)   # e.g. FOH discretization, y_k = C x_k + D u_k
prob = InverseProblem(H, Y)                     # Y: ny × nt measurements

using StructuralVibration                       # Bdp ≠ 0 for FOH(): input at two consecutive steps
dss = c2d(ss_model(K, M, Cv), Δt, FOH())        # state z = [x; ẋ], Cv: damping matrix
H = convolution_matrix(dss, [I zeros(n, n)], nt) # displacements of the n degrees of freedom
```

*References*

- M. Aucejo, O. De Smet, J.-F. Deü. On a space-time regularization for force reconstruction problems. _Mechanical Systems and Signal Processing_, 118:549–567, 2019. #link("https://doi.org/10.1016/j.ymssp.2018.09.002")[doi:10.1016/j.ymssp.2018.09.002]

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `noise_variance` <api-noise_variance>

#el("span", class: "se-api-kind se-api-kind-function")[Function]
]

```julia
#| eval: false
noise_variance(x, snr_dB)
```

Variance of a white noise added to the noise-free signal `x` with a signal-to-noise ratio of `snr_dB` decibels:

```
σ² = mean(|x|²) / 10^(snr_dB / 10)
```

The mean is taken along the last dimension, as in `agwn` of StructuralVibration.jl: one variance for a vector, one variance per row (measurement point) for a matrix `ny × ns` (frequencies or time steps). The result is the noise covariance expected by the keyword `R` of #link(<api-solve>)[`solve`]: `σ² * I` for a vector, the vector of the variances (one per measurement point) for a matrix.

*Inputs*

- `x` - `AbstractVector` or `AbstractMatrix`: noise-free signal
- `snr_dB` - `Real`: signal-to-noise ratio, in dB

*Outputs*

- `σ²` - `Real` (vector `x`) or `Vector` (matrix `x`, one variance per row): noise variance

*Example*

```julia
#| eval: false
y0 = H * uref
y = agwn(y0, 30) # StructuralVibration.jl
sol = solve(InverseProblem(H, y), Bayesian(Lq(1.0)); R = noise_variance(y0, 30) * I)
```

]

= Regularization terms

Priors on the sources: ℓq norms, mixed norms, ARD prior and region-wise groups.

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `Lq` <api-Lq>

#el("span", class: "se-api-kind se-api-kind-type")[Type]
]

```julia
#| eval: false
Lq(q; L = I)
```

`ℓq` (quasi-)norm regularization term `R(u) = ‖L u‖_q^q = Σᵢ |(L u)ᵢ|^q` - equivalently, a generalized Gaussian prior of shape `q` (Aucejo, JSV 2014). `q = 2` promotes distributed (smooth) sources (Tikhonov), `q ≤ 1` localized (sparse) sources (`q = 1`: LASSO). For a matrix unknown `U`, `L` acts on the rows (reconstruction points: `L U`) and the norm is taken entry-wise.

*Inputs*

- `q` - `Real`: norm (shape) parameter, `0 < q ≤ 2`
- `L` - `AbstractMatrix` or `UniformScaling`: operator acting on the rows of the unknown (spatial smoothing operator, identity by default)

*Outputs*

- `term` - `Lq`: regularization term

*Example*

```julia
#| eval: false
sol = solve(prob, Additive(Lq(2.0); λ = GCV())) # Tikhonov
sol = solve(prob, Multiplicative(Lq(1.0)))      # localized sources
D = diff_operator(30, 1)                        # distributed sources: smoothness prior
sol = solve(prob, Multiplicative(Lq(2.0; L = D)))
```

*References*

- M. Aucejo. Structural source identification using a generalized Tikhonov regularization. _Journal of Sound and Vibration_, 333(22):5693–5707, 2014. #link("https://doi.org/10.1016/j.jsv.2014.06.027")[doi:10.1016/j.jsv.2014.06.027]

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `Lpq` <api-Lpq>

#el("span", class: "se-api-kind se-api-kind-type")[Type]
]

```julia
#| eval: false
Lpq(p, q; L = I, Lc = nothing, samples = nothing)
```

Mixed `ℓp,q` regularization term for matrix unknowns (rows = reconstruction points, columns = frequencies or time samples):

```
R(U) = ‖L U Lcᵀ‖_{p,q}^q = Σᵢ (Σⱼ |(L U Lcᵀ)ᵢⱼ|^p)^(q/p)
```

`L` acts on the rows (space, `Ls` in MSSP 2018) and `Lc` on the columns (frequencies / time samples, `Lf` in MSSP 2018, Eqs. (10)–(15): global operator `kron(Lc, L)` on `vec(U)`), e.g. `Lc = diff_operator(nf, 1; h = Δf)` to promote the continuity of the spectra. Mixed norms are used for space–frequency (Aucejo & De Smet, MSSP 2018) and space–time (Aucejo et al., MSSP 2019) reconstructions, and solved by the IR algorithm of Aucejo & De Smet (MSSP 2020). An operator on the columns couples the samples in the linear systems: the problem is then assembled and solved as a whole with sparse Cholesky factorizations.

For a *vectorized* problem (`u = vec(U)`, see #link(<api-space_sample_operator>)[`space_sample_operator`] and #link(<api-sample_rows>)[`sample_rows`]), `samples` gives the number of columns of `L u`: the vector `L u` of the group is reshaped (column-major, i.e. points fastest) into a `(length(L u)/samples) × samples` matrix before computing the mixed norm. With `L = space_sample_operator(n, ns; Lc = Ls)`, `samples = size(Ls, 1)`; with `L = I`, `samples = ns`.

*Inputs*

- `p` - `Real`: norm parameter on the columns (spectral/temporal content), `0 < p ≤ 2` (`p ≤ 1`: narrow-band or impulsive, `p = 2`: broadband or continuous)
- `q` - `Real`: norm parameter on the rows (spatial distribution), `0 < q ≤ 2` (`q ≤ 1`:   localized, `q = 2`: distributed)
- `L` - `AbstractMatrix` or `UniformScaling`: operator acting on the rows (identity by default), or on `vec(U)` for a vectorized problem
- `Lc` - `Nothing` or `AbstractMatrix`: operator acting on the columns (`ns` columns) for a space–frequency or space–time problem (`nothing`: none)
- `samples` - `Nothing` or `Integer`: number of columns of `L u` for a vectorized problem (`nothing`: matrix unknown); not used with `Lc`

*Outputs*

- `term` - `Lpq`: regularization term

*Example*

```julia
#| eval: false
prob = InverseProblem(Hs, Y)                            # space–frequency problem, U: nu × nf
sol = solve(prob, Multiplicative(Lpq(2, 0.5)))          # ℓ2 over the frequencies, ℓ0.5 over the points
Lf = diff_operator(size(Y, 2), 1)                       # smoothness along the frequencies
sol = solve(prob, Multiplicative(Lpq(2, 0.5; Lc = Lf))) # assembled problem
```

*References*

- M. Aucejo, O. De Smet. A space-frequency multiplicative regularization for force reconstruction problems. _Mechanical Systems and Signal Processing_, 104:1–18, 2018. #link("https://doi.org/10.1016/j.ymssp.2017.10.027")[doi:10.1016/j.ymssp.2017.10.027]
- M. Aucejo, O. De Smet, J.-F. Deü. On a space-time regularization for force reconstruction problems. _Mechanical Systems and Signal Processing_, 118:549–567, 2019. #link("https://doi.org/10.1016/j.ymssp.2018.09.002")[doi:10.1016/j.ymssp.2018.09.002]
- M. Aucejo, O. De Smet. A novel algorithm for solving multiplicative mixed-norm regularization problems. _Mechanical Systems and Signal Processing_, 140:106887, 2020. #link("https://doi.org/10.1016/j.ymssp.2020.106887")[doi:10.1016/j.ymssp.2020.106887]

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `ARD` <api-ARD>

#el("span", class: "se-api-kind se-api-kind-type")[Type]
]

```julia
#| eval: false
ARD(; L = I)
```

Automatic Relevance Determination prior of the #link(<api-Bayesian>)[`Bayesian`] formulation: one zero-mean Gaussian prior per component of `v = L u`, each with its own precision `τ_i` estimated from the data.

```
p(v_i | τ_i) ∝ exp(-φ τ_i |v_i|²),  τ_i ~ Gamma(1, b), b → 0 (φ = 1/2 real, 1 complex)
```

`Bayesian(ARD())` is the Relevance Vector Regression (Tipping, JMLR 2001). The prior is Gaussian component-wise, but the precisions of the irrelevant components grow without bound, so that the estimate is sparse. Unlike #link(<api-Lq>)[`Lq`], it has no shape parameter and is not available for the additive and multiplicative formulations.

*Inputs*

- `L` - `AbstractMatrix` or `UniformScaling`: operator acting on the rows of the unknown (identity by default)

*Outputs*

- `term` - `ARD`: prior, to be passed to #link(<api-Bayesian>)[`Bayesian`]

*Example*

```julia
#| eval: false
sol = solve(prob, Bayesian(ARD()))     # relevance vector regression
sol.hyper.τs                           # prior precision of each component
```

*References*

- M. E. Tipping. Sparse Bayesian learning and the relevance vector machine. _Journal of Machine Learning Research_, 1:211–244, 2001.

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `Groups` <api-Groups>

#el("span", class: "se-api-kind se-api-kind-type")[Type]
]

```julia
#| eval: false
Groups(rows₁ => term₁, rows₂ => term₂, ...)
```

Group (region-wise) regularization, or local priors (Aucejo & De Smet, MSSP 2016), `R(u) = Σ_g R_g(L_g u_g)`, where `u_g` gathers the rows `rows_g` of the unknown and `L_g` is the operator `L` of `term_g`. The groups must form a partition of the rows.

```julia
#| eval: false
Groups(inner => Lq(0.5), boundary => Lq(2.0; L = D₂))
```

*Inputs*

- `rows_g => term_g` - `Pair{<:Any, <:NormTerm}`: row indices of the group and its regularization term (`Lq` or `Lpq`, with its own smoothing operator)

*Outputs*

- `G` - `Groups`: group regularization term

*Example*

```julia
#| eval: false
G = Groups(1:10 => Lq(1.0), 11:30 => Lq(2.0; L = diff_operator(20, 1)))
sol = solve(prob, Multiplicative(G))                        # one parameter for all the groups
sol = solve(prob, Multiplicative(G; multiparameter = true)) # one parameter per group
```

*References*

- M. Aucejo, O. De Smet. Bayesian source identification using local priors. _Mechanical Systems and Signal Processing_, 66–67:120–136, 2016. #link("https://doi.org/10.1016/j.ymssp.2015.05.004")[doi:10.1016/j.ymssp.2015.05.004]

]

= Smoothing operators

Finite-difference operators and helpers for vectorized space–frequency or space–time problems.

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `fd_weights` <api-fd_weights>

#el("span", class: "se-api-kind se-api-kind-function")[Function]
]

```julia
#| eval: false
fd_weights(h, npts, order)
```

Finite-difference weights on a uniform grid (port of `ufdwt`, G. von Winckel). Each row contains the weights of one stencil of `npts` consecutive points: row `r` approximates the derivative at the `r`-th point of the stencil (row 1: forward scheme, last row: backward scheme, middle row: centered scheme when `npts` is odd).

*Inputs*

- `h` - `Real`: grid spacing
- `npts` - `Integer`: number of points of the scheme
- `order` - `Integer`: order of the derivative, `order < npts`

*Outputs*

- `W` - `Matrix{Float64}`: `npts × npts` weight matrix

*Example*

```julia
#| eval: false
W = fd_weights(0.1, 3, 1) # 3-point schemes of the first derivative, h = 0.1
W[2, :]                   # centered scheme: [-5.0, 0.0, 5.0]
```

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `diff_operator` <api-diff_operator>

#el("span", class: "se-api-kind se-api-kind-function")[Function]
]

```julia
#| eval: false
diff_operator(n, order; npts = default, h = 1.0)
```

Finite-difference operator of a 1D uniform grid of `n` points (port of `Dx_1D`).

- minimal scheme (`npts = order + 1`): `(n - order) × n` matrix, one stencil of `npts` consecutive points per row, without boundary rows (forward differences for `order = 1`, second differences of the interior points for `order = 2`);
- centered scheme (`npts` odd, `npts > order + 1`): `n × n` matrix, the first and last points use off-centered stencils of the same size.

*Inputs*

- `n` - `Integer`: number of points
- `order` - `Integer`: order of the derivative (`0` gives the identity)
- `npts` - `Integer`: number of points of the scheme — by default the smallest odd number of points (`3` for `order = 1`: centered `n × n`; `3` for `order = 2`: minimal `(n - 2) × n`)
- `h` - `Real`: grid spacing

*Outputs*

- `L` - `SparseMatrixCSC{Float64}`: finite-difference operator

*Example*

```julia
#| eval: false
D1 = diff_operator(50, 1; h = 0.02) # centered first derivative, 50 × 50
D2 = diff_operator(50, 2)           # second differences of the interior points, 48 × 50
D4 = diff_operator(50, 2; npts = 5) # centered 5-point second derivative, 50 × 50
```

#html.elem("hr", attrs: (class: "se-api-sep"))

```julia
#| eval: false
diff_operator(coords, dir; order = 1, npts = default, atol = 1e-6 × extent)
```

Finite-difference operator along the direction `dir` of a structured point cloud (2D or 3D mesh, e.g. the reconstruction points of a group). The points are gathered in grid lines along `dir` (same other coordinates, within `atol`); the 1D operator is applied along each line, with its own spacing, which must be uniform.

*Inputs*

- `coords` - `AbstractMatrix{<:Real}`: `n × d` coordinates of the points, in the order of the unknown (or of the rows of a group)
- `dir` - `Integer`: direction of the derivative (`1`: x, `2`: y, `3`: z)
- `order` - `Integer`: order of the derivative
- `npts` - `Integer`: number of points of the scheme (see `diff_operator(n, order)`)
- `atol` - `Real`: tolerance used to identify the grid lines and check the uniform spacing

*Outputs*

- `L` - `SparseMatrixCSC{Float64}`: finite-difference operator — `n × n` for a centered scheme (row `i`: derivative at point `i`), `(n - order × nlines) × n` for a minimal scheme (`npts = order + 1`)

*Example*

```julia
#| eval: false
xs, ys = range(0, 1, length = 5), range(0, 0.5, length = 3)
coords = [repeat(xs, 3) repeat(ys, inner = 5)] # 15 points of a 5 × 3 grid
Dx = diff_operator(coords, 1)                  # first derivative along x, 15 × 15
Dyy = diff_operator(coords, 2; order = 2)      # second differences along y, 5 × 15
```

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `space_sample_operator` <api-space_sample_operator>

#el("span", class: "se-api-kind se-api-kind-function")[Function]
]

```julia
#| eval: false
space_sample_operator(nu, ns; L = I, Lc = I)
```

Operator of a vectorized space–frequency or space–time problem, acting on `u = vec(U)` (`U`: `nu × ns`, rows = reconstruction points, columns = frequencies or time samples):

```julia
#| eval: false
L = kron(Lc, L),  L * vec(U) = vec(L * U * transpose(Lc))
```

- `Lc = Lf`, `L = I`: smoothing along the frequencies / time samples at each point (e.g. `Lf = diff_operator(ns, 1; h = Δf)`);
- `Lc = I`, `L = Lx`: spatial smoothing at each frequency / time sample;
- both: product of the two operators (mixed derivative, MSSP 2018 Eq. (15)). For a sum of penalties, stack the operators: `[space_sample_operator(nu, ns; Lc = Lf); space_sample_operator(nu, ns; L = Lx)]`.

*Inputs*

- `nu` - `Integer`: number of reconstruction points (rows of `U`)
- `ns` - `Integer`: number of frequencies or time samples (columns of `U`)
- `L` - `AbstractMatrix` or `UniformScaling`: operator acting on the rows (`nu` columns)
- `Lc` - `AbstractMatrix` or `UniformScaling`: operator acting on the columns (`ns` columns)

*Outputs*

- `L` - `SparseMatrixCSC`: operator of size `(size(Lc, 1)·size(L, 1)) × (ns·nu)`

*Example*

```julia
#| eval: false
nu, ns = 30, 50
U = randn(nu, ns)
Lf = diff_operator(ns, 1)
L = space_sample_operator(nu, ns; Lc = Lf) # derivative along the frequencies at each point
L * vec(U) ≈ vec(U * transpose(Lf))        # true
```

*References*

- M. Aucejo, O. De Smet. A space-frequency multiplicative regularization for force reconstruction problems. _Mechanical Systems and Signal Processing_, 104:1–18, 2018. #link("https://doi.org/10.1016/j.ymssp.2017.10.027")[doi:10.1016/j.ymssp.2017.10.027]

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `sample_rows` <api-sample_rows>

#el("span", class: "se-api-kind se-api-kind-function")[Function]
]

```julia
#| eval: false
sample_rows(rows, nu, ns)
```

Indices, in a vectorized problem `u = vec(U)` (`U`: `nu × ns`), of the points `rows` at all the frequencies or time samples (port of `define_group_mixed`). The points vary fastest, so that `space_sample_operator(length(rows), ns; …)` is the smoothing operator of the group.

*Inputs*

- `rows` - `AbstractVector{<:Integer}`: reconstruction points of the group
- `nu` - `Integer`: number of reconstruction points
- `ns` - `Integer`: number of frequencies or time samples

*Outputs*

- `idx` - `Vector{Int}`: indices `rows[k] + (j - 1) nu`, `k` fastest, `j = 1:ns`

*Example*

```julia
#| eval: false
nu, ns = 30, 50
idx = sample_rows(1:10, nu, ns) # points 1:10 at the 50 frequencies, in vec(U)
Lg = space_sample_operator(10, ns; Lc = diff_operator(ns, 1))
G = Groups(idx => Lq(1.0; L = Lg), setdiff(1:nu * ns, idx) => Lq(2.0))
H = blockdiag(sparse.(Hs)...)   # assembled space–frequency operator (SparseArrays)
sol = solve(InverseProblem(H, vec(Y)), Multiplicative(G))
```

]

= Formulations

How data fidelity and regularization are combined.

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `Additive` <api-Additive>

#el("span", class: "se-api-kind se-api-kind-type")[Type]
]

```julia
#| eval: false
Additive(prior; λ = LCurve())
```

Additive regularization

```
û = argmin ½‖y - Hu‖²_{R⁻¹} + Σ_g (λ_g/q_g) R_g(L_g u_g)      (real data)
û = argmin  ‖y - Hu‖²_{R⁻¹} + Σ_g  λ_g      R_g(L_g u_g)      (complex data)
```

where `R_g` is the norm `‖·‖_q^q` or `‖·‖_{p,q}^q` of the group and `q_g` its exponent `q`. With these conventions, `λ_g = τs_g / τn` is the ratio of the precisions of the prior and of the noise of the #link(<api-Bayesian>)[`Bayesian`] formulation. The two problems are identical for `q_g = 2`; with real data and `q = 1`, `λ` is the usual parameter of the LASSO, `½‖y - Hu‖² + λ‖u‖₁`.

`Lq(2.0)` gives the Tikhonov regularization, `Lq(1.0)` the LASSO, #link(<api-Groups>)[`Groups`] the group generalized Tikhonov regularization (Aucejo, JSV 2014).

*Inputs*

- `prior` - `RegularizationTerm`: regularization term (`Lq`, `Lpq` or `Groups`)
- `λ` - `Real`, `AbstractVector{<:Real}` or `ParameterChoice`: fixed regularization   parameter, one parameter per group (multi-parameter regularization), or rule selecting it at each iteration (`LCurve()`, `GCV()`, `BayesEstimator()`, `UCurve()`, `Reginska()`, `BayesianLCurve()`; `Discrepancy()`, `UPRE()` if the noise covariance `R` is given to #link(<api-solve>)[`solve`]; `SCurve(level)`)

*Outputs*

- `f` - `Additive`: formulation, to be passed to #link(<api-solve>)[`solve`]

*Example*

```julia
#| eval: false
sol = solve(prob, Additive(Lq(2.0)))             # λ chosen by the L-curve
sol = solve(prob, Additive(Lq(1.0); λ = 1e-3))   # fixed λ
G = Groups(1:10 => Lq(2.0), 11:30 => Lq(2.0))
sol = solve(prob, Additive(G; λ = [1e-3, 1e-1])) # one λ per group
```

*References*

- M. Aucejo. Structural source identification using a generalized Tikhonov regularization. _Journal of Sound and Vibration_, 333(22):5693–5707, 2014. #link("https://doi.org/10.1016/j.jsv.2014.06.027")[doi:10.1016/j.jsv.2014.06.027]

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `Multiplicative` <api-Multiplicative>

#el("span", class: "se-api-kind se-api-kind-type")[Type]
]

```julia
#| eval: false
Multiplicative(prior; multiparameter = false)
```

Multiplicative regularization (Aucejo & De Smet, MSSP 2017, 2018) — no regularization parameter to tune beforehand:

- ordinary multiplicative regularization (OMR): `û = argmin ‖y - Hu‖² · Σ_g s_g R_g(L_g u_g)`, with `s_g = 2/q_g` for real data and 1 for complex data (conventions of #link(<api-Additive>)[`Additive`], without effect if all the groups have the same exponent)
- multi-parameter multiplicative regularization (MPMR): `û = argmin ‖y - Hu‖² · Π_g R_g(L_g u_g)`, which yields one adaptive regularization parameter per group (Aucejo & De Smet, JSV 2020).

*Inputs*

- `prior` - `RegularizationTerm`: regularization term (`Lq`, `Lpq` or `Groups`)
- `multiparameter` - `Bool`: `false` for the OMR (default), `true` for the MPMR

*Outputs*

- `f` - `Multiplicative`: formulation, to be passed to #link(<api-solve>)[`solve`]

*Example*

```julia
#| eval: false
sol = solve(prob, Multiplicative(Lq(1.0))) # λ adapted at each iteration (OMR)
G = Groups(1:10 => Lq(1.0), 11:30 => Lq(2.0))
sol = solve(prob, Multiplicative(G; multiparameter = true)) # one λ per group (MPMR)
sol.λ
```

*References*

- M. Aucejo, O. De Smet. A multiplicative regularization for force reconstruction. _Mechanical Systems and Signal Processing_, 85:730–745, 2017. #link("https://doi.org/10.1016/j.ymssp.2016.09.011")[doi:10.1016/j.ymssp.2016.09.011]
- M. Aucejo, O. De Smet. Further investigation on "A multiplicative regularization for force reconstruction". _Mechanical Systems and Signal Processing_, 104:487–493, 2018. #link("https://doi.org/10.1016/j.ymssp.2017.11.026")[doi:10.1016/j.ymssp.2017.11.026]
- M. Aucejo, O. De Smet. Multi-parameter multiplicative regularization: an application to force reconstruction problems. _Journal of Sound and Vibration_, 469:115135, 2020. #link("https://doi.org/10.1016/j.jsv.2019.115135")[doi:10.1016/j.jsv.2019.115135]

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `Bayesian` <api-Bayesian>

#el("span", class: "se-api-kind se-api-kind-type")[Type]
]

```julia
#| eval: false
Bayesian(prior; τn = default, τs = Estimated(), q = Estimated(), shape_bounds = (0.05, 2.0))
```

Hierarchical Bayesian formulation (Aucejo & De Smet, MSSP 2016, 2019): normal likelihood of covariance `R/τn` (`R`: noise covariance given to #link(<api-solve>)[`solve`]) and, for each group, a generalized Gaussian prior on `L_g u_g` with shape `q_g` and precision `τs_g`:

```
p(u, τn, τs, q | y) ∝ p(y | u, τn) Π_g p(L_g u_g | τs_g, q_g) p(τs_g) p(q_g) p(τn)
```

Each hyperparameter is either optimized (`Estimated()`) or fixed. Real and complex data lead to different distributions (real or circular complex normal and generalized Gaussian laws). Weakly informative Gamma hyperpriors are used for the estimated hyperparameters; the problem is normalized internally, so that they do not depend on the units of the data.

The posterior has several local modes: the MAP depends on the initial solution (keyword `init` of #link(<api-solve>)[`solve`]) and on the initial shapes given by `prior`. A start that is too regularized can lead to the degenerate mode `u ≈ 0`, sometimes with `sol.converged = true`.

With an #link(<api-ARD>)[`ARD`] prior, `Bayesian(ARD())`, the model has one Gaussian prior precision per component of `L u` instead (Relevance Vector Regression, Tipping, JMLR 2001): the signal precisions are always estimated, and `q` and `shape_bounds` are not used.

*Inputs*

- `prior` - `RegularizationTerm`: `Lq` terms (possibly in `Groups`) giving the initial shapes `q_g` and the smoothing operators, or `ARD` terms (possibly in `Groups`, not mixed with `Lq` terms)
- `τn` - `Real` or `Estimated`: noise precision. `τn = 1` means that `R` is the exact noise covariance. By default, `τn = 1` when `R` is given to `solve`, estimated otherwise
- `τs` - `Estimated`, `Real` or `AbstractVector{<:Real}`: signal precisions (one value for  all groups or one per group); `Estimated()` only for an `ARD` prior
- `q` - `Estimated` or `Fixed`: shape parameters estimated, or kept at the values of `prior` (`Lq` terms)
- `shape_bounds` - `Tuple{Real,Real}`: search interval of the estimated shape parameters (`Lq` terms) (default `(0.05, 2.0)`, as in MSSP 2019; the posterior of `q` is not identified close to the lower bound, and smaller bounds slow down the mixing of the full Bayesian inference)

*Outputs*

- `f` - `Bayesian`: formulation, to be passed to #link(<api-solve>)[`solve`]

*Example*

```julia
#| eval: false
sol = solve(prob, Bayesian(Lq(1.0)))              # MAP: u, τn, τs and q estimated
sol.hyper.τn, sol.hyper.τs, sol.hyper.q
sol = solve(prob, Bayesian(Lq(1.0); q = Fixed())) # shape kept at q = 1
sol = solve(prob, Bayesian(Lq(1.0)); R = σ² * I)  # known noise covariance: τn = 1
sol = solve(prob, Bayesian(Lq(1.0); τn = 1 / σ², τs = 10.0, q = Fixed())) # all hyperparameters known
```

*References*

- M. Aucejo, O. De Smet. Bayesian source identification using local priors. _Mechanical Systems and Signal Processing_, 66–67:120–136, 2016. #link("https://doi.org/10.1016/j.ymssp.2015.05.004")[doi:10.1016/j.ymssp.2015.05.004]
- M. Aucejo, O. De Smet. An optimal Bayesian regularization for force reconstruction problems. _Mechanical Systems and Signal Processing_, 126:98–115, 2019. #link("https://doi.org/10.1016/j.ymssp.2019.02.021")[doi:10.1016/j.ymssp.2019.02.021]
- M. E. Tipping. Sparse Bayesian learning and the relevance vector machine. _Journal of Machine Learning Research_, 1:211–244, 2001.

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `Estimated` <api-Estimated>

#el("span", class: "se-api-kind se-api-kind-type")[Type]
]

```julia
#| eval: false
Estimated()
```

Marks a hyperparameter of the #link(<api-Bayesian>)[`Bayesian`] formulation as optimized jointly with the solution (MAP of its full conditional distribution).

*Example*

```julia
#| eval: false
# R known up to a scale factor: the noise precision τn is estimated
sol = solve(prob, Bayesian(Lq(1.0); τn = Estimated()); R = σ² * I)
sol.hyper.τn
```

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `Fixed` <api-Fixed>

#el("span", class: "se-api-kind se-api-kind-type")[Type]
]

```julia
#| eval: false
Fixed()
```

Keeps the shape parameters `q_g` of the #link(<api-Bayesian>)[`Bayesian`] formulation at the values given in the prior (`Lq(q_g)`).

*Example*

```julia
#| eval: false
G = Groups(1:10 => Lq(0.5), 11:30 => Lq(2.0))
sol = solve(prob, Bayesian(G; q = Fixed()))
sol.hyper.q                                 # [0.5, 2.0]
```

]

= Parameter choice rules

Selection or initialization of the regularization parameter.

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `LCurve` <api-LCurve>

#el("span", class: "se-api-kind se-api-kind-type")[Type]
]

```julia
#| eval: false
LCurve()
```

L-curve principle (Hansen & O'Leary, SIAM J. Sci. Comput. 1993): the parameter at the corner of the L-curve `(log ‖y - Hu‖, log ‖Lu‖)`, i.e. maximizing its signed curvature (positive at the corner). The selected solution does not depend on the units of `y` and `H`.

Default rule of #link(<api-Additive>)[`Additive`], and of the initial solution of #link(<api-Bayesian>)[`Bayesian`] problems solved by #link(<api-MAP>)[`MAP`] (except for sparse operators, for which the SVD is not available).

*Example*

```julia
#| eval: false
sol = solve(prob, Additive(Lq(2.0); λ = LCurve())) # λ of the Tikhonov solution
sol = solve(prob, Multiplicative(Lq(1.0)); init = LCurve()) # initial Tikhonov solution of the IR algorithm
```

*References*

- P. C. Hansen, D. P. O'Leary. The use of the L-curve in the regularization of discrete ill-posed problems. _SIAM Journal on Scientific Computing_, 14(6):1487–1503, 1993. #link("https://doi.org/10.1137/0914086")[doi:10.1137/0914086]

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `GCV` <api-GCV>

#el("span", class: "se-api-kind se-api-kind-type")[Type]
]

```julia
#| eval: false
GCV()
```

Generalized Cross Validation (Golub, Heath & Wahba, Technometrics 1979).

*Example*

```julia
#| eval: false
sol = solve(prob, Additive(Lq(2.0); λ = GCV()))
sol.λ
```

*References*

- G. H. Golub, M. Heath, G. Wahba. Generalized cross-validation as a method for choosing a good ridge parameter. _Technometrics_, 21(2):215–223, 1979. #link("https://doi.org/10.1080/00401706.1979.10489751")[doi:10.1080/00401706.1979.10489751]

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `BayesEstimator` <api-BayesEstimator>

#el("span", class: "se-api-kind se-api-kind-type")[Type]
]

```julia
#| eval: false
BayesEstimator()
```

Bayesian estimator: the parameter maximizing the marginal posterior of the regularization parameter (minimum of the functional `J_MAP`, Pereira et al., Appl. Acoust. 2015).

*Example*

```julia
#| eval: false
sol = solve(prob, Additive(Lq(2.0); λ = BayesEstimator()))
sol.λ
```

*References*

- A. Pereira, J. Antoni, Q. Leclère. Empirical Bayesian regularization of the inverse acoustic problem. _Applied Acoustics_, 97:11–29, 2015. #link("https://doi.org/10.1016/j.apacoust.2015.03.008")[doi:10.1016/j.apacoust.2015.03.008]

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `UCurve` <api-UCurve>

#el("span", class: "se-api-kind se-api-kind-type")[Type]
]

```julia
#| eval: false
UCurve()
```

U-curve (Krawczyk-Stańdo & Rudnicki, Int. J. Appl. Math. Comput. Sci. 2007): the parameter at the interior minimum of `U(λ) = 1/‖y - Hu‖² + 1/(γ₁² ‖Lu‖²)`, `γ₁` being the largest (generalized) singular value of `(H, L)`. The factor `γ₁²` amounts to normalizing `H`: the selected solution does not depend on the units of `y` and `H`. The original paper uses the curvature of `U` near its left vertical branch, which depends on the scale of the plot; the minimum is more stable. The rule tends to over-regularize, especially at low noise levels: prefer another rule in that case.

If `U` has no interior minimum, the parameter of #link(<api-LCurve>)[`LCurve`] is used, `solve` displays a warning and `sol.hyper.rule_satisfied` is `false`.

*Example*

```julia
#| eval: false
sol = solve(prob, Additive(Lq(2.0); λ = UCurve()))
```

*References*

- D. Krawczyk-Stańdo, M. Rudnicki. Regularization parameter selection in discrete ill-posed problems — the use of the U-curve. _International Journal of Applied Mathematics and Computer Science_, 17(2):157–164, 2007. #link("https://doi.org/10.2478/v10006-007-0014-3")[doi:10.2478/v10006-007-0014-3]

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `Reginska` <api-Reginska>

#el("span", class: "se-api-kind se-api-kind-type")[Type]
]

```julia
#| eval: false
Reginska(; μ = 1.0)
```

Regińska's criterion (SIAM J. Sci. Comput. 1996): the parameter at the interior minimum of `‖y - Hu‖² ‖Lu‖^(2μ)`, i.e. the point of the L-curve in log-log scale whose tangent has slope `-1/μ`. At the minimum, `λ = μ ‖y - Hu‖² / ‖Lu‖²`: with `μ = 1` and quadratic terms, it is a fixed point of the #link(<api-Multiplicative>)[`Multiplicative`] formulation.

If the criterion has no interior minimum, the parameter of #link(<api-LCurve>)[`LCurve`] is used, `solve` displays a warning and `sol.hyper.rule_satisfied` is `false`.

*Inputs*

- `μ` - `Real`: exponent, the regularization increases with `μ`

*Example*

```julia
#| eval: false
sol = solve(prob, Additive(Lq(2.0); λ = Reginska()))
sol = solve(prob, Additive(Lq(2.0); λ = Reginska(μ = 0.5)))
```

*References*

- T. Regińska. A regularization parameter in discrete ill-posed problems. _SIAM Journal on Scientific Computing_, 17(3):740–749, 1996. #link("https://doi.org/10.1137/S1064827593252672")[doi:10.1137/S1064827593252672]

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `BayesianLCurve` <api-BayesianLCurve>

#el("span", class: "se-api-kind se-api-kind-type")[Type]
]

```julia
#| eval: false
BayesianLCurve(; criterion = MarginalMAP(), prior = GammaPrior())
```

Bayesian L-curve (Antoni, Idier & Bourguignon, Inverse Problems 2023). The noise and prior precisions are integrated out with the hyperpriors `prior`: the negative logarithms of the marginal likelihood and of the marginal prior are the two branches `(ζ, η)` of an L-curve, which takes the number of data `m` and the number of regularized components `K` (rank of `L`) into account. Its corner is located by `criterion`.

With the default options, the parameter is the interior minimum of `m log ‖y - Hu‖² + K log ‖Lu‖²`, i.e. #link(<api-Reginska>)[`Reginska`] with `μ = K / m`. For non-quadratic terms, the L-curve is that of the weighted quadratic problem solved at each iteration.

If the criterion (`MarginalMAP`, `MinimumSpeed`) has no interior minimum, the parameter of #link(<api-LCurve>)[`LCurve`] is used, `solve` displays a warning and `sol.hyper.rule_satisfied` is `false`.

*Inputs*

- `criterion` - `LCurveCriterion`: #link(<api-MarginalMAP>)[`MarginalMAP`] (default), #link(<api-MaximumCurvature>)[`MaximumCurvature`], #link(<api-MinimumSpeed>)[`MinimumSpeed`] or #link(<api-MaximumAngularSpeed>)[`MaximumAngularSpeed`]
- `prior` - `PrecisionPrior`: hyperpriors of the precisions, #link(<api-GammaPrior>)[`GammaPrior`] (default), #link(<api-InverseGammaPrior>)[`InverseGammaPrior`] or #link(<api-SquareRootPrior>)[`SquareRootPrior`]

*Example*

```julia
#| eval: false
sol = solve(prob, Additive(Lq(2.0); λ = BayesianLCurve()))
sol = solve(prob, Additive(Lq(2.0); λ = BayesianLCurve(criterion = MaximumCurvature(), prior = GammaPrior(βn = 1e-3))))
```

*References*

- J. Antoni, J. Idier, S. Bourguignon. A Bayesian interpretation of the L-curve. _Inverse Problems_, 39(6):065016, 2023. #link("https://doi.org/10.1088/1361-6420/accdfc")[doi:10.1088/1361-6420/accdfc]

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `Discrepancy` <api-Discrepancy>

#el("span", class: "se-api-kind se-api-kind-type")[Type]
]

```julia
#| eval: false
Discrepancy(; τ = 1.0)
```

Morozov discrepancy principle: the largest parameter for which the residual does not exceed the noise level, `‖y - Hu‖² ≤ τ² E‖n‖²` (Bauer & Lukas, Math. Comput. Simul. 2011). The noise covariance must be given by the keyword `R` of #link(<api-solve>)[`solve`]: for the whitened data, the condition is `‖y - Hu‖²_{R⁻¹} ≤ τ² m`, `m` being the number of data.

The solution is sensitive to an underestimated noise level: `τ > 1` gives a safety margin. If the bound cannot be reached (residual larger than the bound for any parameter, or data below the noise level), `solve` displays a warning and `sol.hyper.rule_satisfied` is `false`.

*Inputs*

- `τ` - `Real`: safety factor on the noise level (1: expected norm of the noise)

*Example*

```julia
#| eval: false
sol = solve(prob, Additive(Lq(2.0); λ = Discrepancy()); R = σ² * I)
sol = solve(prob, Additive(Lq(1.0); λ = Discrepancy(τ = 1.1)); R = σ² * I)
```

*References*

- F. Bauer, M. A. Lukas. Comparing parameter choice methods for regularization of ill-posed problems. _Mathematics and Computers in Simulation_, 81(9):1795–1841, 2011. #link("https://doi.org/10.1016/j.matcom.2011.01.016")[doi:10.1016/j.matcom.2011.01.016]

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `UPRE` <api-UPRE>

#el("span", class: "se-api-kind se-api-kind-type")[Type]
]

```julia
#| eval: false
UPRE()
```

Unbiased Predictive Risk Estimator: the parameter minimizing an unbiased estimate of the predictive risk `E‖H(u - u_true)‖² / m` (Lin & Wohlberg, SSIAI 2008). The noise covariance must be given by the keyword `R` of #link(<api-solve>)[`solve`].

*Example*

```julia
#| eval: false
sol = solve(prob, Additive(Lq(2.0); λ = UPRE()); R = σ² * I)
```

*References*

- Y. Lin, B. Wohlberg. Application of the UPRE method to optimal parameter selection for large scale regularization problems. _IEEE Southwest Symposium on Image Analysis and Interpretation_, 89–92, 2008. #link("https://doi.org/10.1109/SSIAI.2008.4512292")[doi:10.1109/SSIAI.2008.4512292]

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `SCurve` <api-SCurve>

#el("span", class: "se-api-kind se-api-kind-type")[Type]
]

```julia
#| eval: false
SCurve(level)
```

S-curve (Kolehmainen et al., Inverse Problems 2012; Hämäläinen et al., SIAM J. Sci. Comput. 2013): the parameter for which the regularization term of the solution is equal to a level known a priori, `R(L u) = level`, e.g. `‖u‖₁` for `Lq(1.0)` and `‖u‖²` for `Lq(2.0)`. The level is estimated from a reference source, a previous reconstruction or an order of magnitude of the solution.

With #link(<api-Groups>)[`Groups`], the level is the sum of the regularization terms. For a space–frequency problem solved frequency by frequency, the same level is used at each frequency. If the level cannot be reached, `solve` displays a warning and `sol.hyper.rule_satisfied` is `false`. This rule cannot be used as `init`.

*Inputs*

- `level` - `Real`: expected value of the regularization term

*Example*

```julia
#| eval: false
sol = solve(prob, Additive(Lq(1.0); λ = SCurve(norm(uref, 1))))
```

*References*

- V. Kolehmainen, M. Lassas, K. Niinimäki, S. Siltanen. Sparsity-promoting Bayesian inversion. _Inverse Problems_, 28(2):025005, 2012. #link("https://doi.org/10.1088/0266-5611/28/2/025005")[doi:10.1088/0266-5611/28/2/025005]
- K. Hämäläinen, A. Kallonen, V. Kolehmainen, M. Lassas, K. Niinimäki, S. Siltanen. Sparse tomography. _SIAM Journal on Scientific Computing_, 35(3):B644–B665, 2013. #link("https://doi.org/10.1137/120876277")[doi:10.1137/120876277]

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `Heuristic` <api-Heuristic>

#el("span", class: "se-api-kind se-api-kind-type")[Type]
]

```julia
#| eval: false
Heuristic()
```

Heuristic initial value of the regularization parameter (Aucejo & De Smet, MSSP 2017): the geometric mean of the extreme admissible values derived from the (generalized) singular values of `(H, L)`. Only used to initialize iterative algorithms (`init` keyword).

*Example*

```julia
#| eval: false
sol = solve(prob, Multiplicative(Lq(1.0)); init = Heuristic()) # default initialization
```

*References*

- M. Aucejo, O. De Smet. A multiplicative regularization for force reconstruction. _Mechanical Systems and Signal Processing_, 85:730–745, 2017. #link("https://doi.org/10.1016/j.ymssp.2016.09.011")[doi:10.1016/j.ymssp.2016.09.011]

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `LambdaMax` <api-LambdaMax>

#el("span", class: "se-api-kind se-api-kind-type")[Type]
]

```julia
#| eval: false
LambdaMax()
```

Initial regularization parameter `λ = ‖2 Hᴴ y‖∞` (whitened `H` and `y`): the smallest value for which the ℓ1-regularized solution of a complex problem is zero, i.e. twice the smallest one for real data (convention of #link(<api-Additive>)[`Additive`]) (Kim et al., IEEE 2007). Only used to initialize iterative algorithms (`init` keyword); default initialization of `Bayesian(ARD())`.

*Example*

```julia
#| eval: false
sol = solve(InverseProblem(Hs, Y), Multiplicative(Lpq(2, 0.5)); init = LambdaMax())
```

*References*

- S.-J. Kim, K. Koh, M. Lustig, S. Boyd, D. Gorinevsky. An interior-point method for large-scale ℓ1-regularized least squares. _IEEE Journal of Selected Topics in Signal Processing_, 1(4):606–617, 2007. #link("https://doi.org/10.1109/JSTSP.2007.910971")[doi:10.1109/JSTSP.2007.910971]

]

= Bayesian L-curve

Criteria and hyperpriors of the rule `BayesianLCurve`.

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `MarginalMAP` <api-MarginalMAP>

#el("span", class: "se-api-kind se-api-kind-type")[Type]
]

```julia
#| eval: false
MarginalMAP()
```

Interior minimum of the sum `J₁ = ζ + η` of the two branches of the Bayesian L-curve: most probable solution, the noise and prior precisions being integrated out (Antoni et al., 2023, Eq. (26)). It is the point of the curve whose tangent has slope -1. Default and smoothest criterion of #link(<api-BayesianLCurve>)[`BayesianLCurve`].

*Example*

```julia
#| eval: false
sol = solve(prob, Additive(Lq(2.0); λ = BayesianLCurve(criterion = MarginalMAP())))
```

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `MaximumCurvature` <api-MaximumCurvature>

#el("span", class: "se-api-kind se-api-kind-type")[Type]
]

```julia
#| eval: false
MaximumCurvature()
```

Maximum of the signed curvature `κ` of the Bayesian L-curve (Antoni et al., 2023, Eq. (6)).

*Example*

```julia
#| eval: false
sol = solve(prob, Additive(Lq(2.0); λ = BayesianLCurve(criterion = MaximumCurvature())))
```

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `MinimumSpeed` <api-MinimumSpeed>

#el("span", class: "se-api-kind se-api-kind-type")[Type]
]

```julia
#| eval: false
MinimumSpeed()
```

Interior minimum of the squared speed `J₂ = ζ′² + η′²` on the Bayesian L-curve, the curve parameter being `log λ` (Antoni et al., 2023, Eq. (48)): the solution is then the least sensitive to `λ`.

*Example*

```julia
#| eval: false
sol = solve(prob, Additive(Lq(2.0); λ = BayesianLCurve(criterion = MinimumSpeed())))
```

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `MaximumAngularSpeed` <api-MaximumAngularSpeed>

#el("span", class: "se-api-kind se-api-kind-type")[Type]
]

```julia
#| eval: false
MaximumAngularSpeed()
```

Maximum of the angular speed `J₃ = (ζ′η″ - ζ″η′) / (ζ′² + η′²)` of the normal to the Bayesian L-curve, the curve parameter being `log λ` (Antoni et al., 2023, Eq. (52)): the parameter is then the least sensitive to the relative weight of the two branches.

*Example*

```julia
#| eval: false
sol = solve(prob, Additive(Lq(2.0); λ = BayesianLCurve(criterion = MaximumAngularSpeed())))
```

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `GammaPrior` <api-GammaPrior>

#el("span", class: "se-api-kind se-api-kind-type")[Type]
]

```julia
#| eval: false
GammaPrior(; αn = 0, βn = 0, αs = 0, βs = 0)
```

Gamma hyperpriors `p(τ) ∝ τ^(α-1) exp(-βτ)` of the precisions of the Bayesian L-curve (Antoni et al., 2023, Eq. (55)). The default values give Jeffreys hyperprior `p(τ) ∝ 1/τ`, for which the L-curve is in log-log scale. The rates `βn`, `βs` avoid the divergence of the branches for a vanishing residual or solution: for a low noise level, increasing `βn` prevents the regularization parameter from collapsing.

*Inputs*

- `αn`, `βn` - `Real`: shape and rate of the noise precision (normalized units: `βn` is relative to the mean square of the data)
- `αs`, `βs` - `Real`: shape and rate of the prior precision (normalized units)

*Example*

```julia
#| eval: false
rule = BayesianLCurve(prior = GammaPrior(βn = 1e-3))
```

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `InverseGammaPrior` <api-InverseGammaPrior>

#el("span", class: "se-api-kind se-api-kind-type")[Type]
]

```julia
#| eval: false
InverseGammaPrior(; αn = 0.1, βn = 1e-10, αs = 0.1, βs = 1e-10)
```

Inverse Gamma hyperpriors `p(τ) ∝ τ^(-α-1) exp(-β/τ)` of the precisions of the Bayesian L-curve (Antoni et al., 2023, Eq. (64)).

*Inputs*

- `αn`, `βn` - `Real`: shape and rate of the noise precision (normalized units)
- `αs`, `βs` - `Real`: shape and rate of the prior precision (normalized units)

*Example*

```julia
#| eval: false
rule = BayesianLCurve(prior = InverseGammaPrior())
```

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `SquareRootPrior` <api-SquareRootPrior>

#el("span", class: "se-api-kind se-api-kind-type")[Type]
]

```julia
#| eval: false
SquareRootPrior(; τn, τs)
```

Square-root L-curve `(√(m τn) ‖y - Hu‖, √(K τs) ‖Lu‖)`: inverse Gamma hyperpriors built from guess values of the precisions (Antoni et al., 2023, Eq. (66)). The result only depends on the ratio `τs / τn`. The iterative update of the guess values proposed in the paper (Eq. (68)) has the same fixed point as the default #link(<api-GammaPrior>)[`GammaPrior`] with #link(<api-MarginalMAP>)[`MarginalMAP`].

*Inputs*

- `τn` - `Real`: guess value of the noise precision (normalized units: signal-to-noise power ratio)
- `τs` - `Real`: guess value of the prior precision (normalized units)

*Example*

```julia
#| eval: false
rule = BayesianLCurve(prior = SquareRootPrior(τn = 400, τs = 1))   # signal-to-noise ratio of 26 dB
```

]

= Algorithms

Resolution algorithms, passed as third argument of `solve`.

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `IR` <api-IR>

#el("span", class: "se-api-kind se-api-kind-type")[Type]
]

```julia
#| eval: false
IR()
```

Iteratively Reweighted algorithm derived from the direct application of the first-order optimality condition (Aucejo & De Smet, JSV 2020; MSSP 2020). Algorithm of the additive and multiplicative formulations.

*Example*

```julia
#| eval: false
# same as solve(prob, Multiplicative(Lq(1.0)))
sol = solve(prob, Multiplicative(Lq(1.0)), IR())
sol.iterations, sol.converged
```

*References*

- M. Aucejo, O. De Smet. Multi-parameter multiplicative regularization: an application to force reconstruction problems. _Journal of Sound and Vibration_, 469:115135, 2020. #link("https://doi.org/10.1016/j.jsv.2019.115135")[doi:10.1016/j.jsv.2019.115135]
- M. Aucejo, O. De Smet. A novel algorithm for solving multiplicative mixed-norm regularization problems. _Mechanical Systems and Signal Processing_, 140:106887, 2020. #link("https://doi.org/10.1016/j.ymssp.2020.106887")[doi:10.1016/j.ymssp.2020.106887]

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `MAP` <api-MAP>

#el("span", class: "se-api-kind se-api-kind-type")[Type]
]

```julia
#| eval: false
MAP()
```

Maximum a posteriori estimate of the hierarchical Bayesian model — optimal Bayesian regularization (Aucejo & De Smet, MSSP 2019). Default algorithm for #link(<api-Bayesian>)[`Bayesian`] with `Lq` priors.

*Example*

```julia
#| eval: false
# same as solve(prob, Bayesian(Lq(1.0)))
sol = solve(prob, Bayesian(Lq(1.0)), MAP())
```

*References*

- M. Aucejo, O. De Smet. An optimal Bayesian regularization for force reconstruction problems. _Mechanical Systems and Signal Processing_, 126:98–115, 2019. #link("https://doi.org/10.1016/j.ymssp.2019.02.021")[doi:10.1016/j.ymssp.2019.02.021]

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `Gibbs` <api-Gibbs>

#el("span", class: "se-api-kind se-api-kind-type")[Type]
]

```julia
#| eval: false
Gibbs(; nsamples = 5000, burnin = 2000, thin = 1, nchains = 4, leapfrog = 10, u_step = ModeApproximation(), rng = Random.default_rng())
```

Full Bayesian inference of the hierarchical model of #link(<api-Bayesian>)[`Bayesian`] (Aucejo & De Smet, MSSP 2018). With `Lq` priors (possibly in `Groups`): hybrid Gibbs sampler drawing, at each iteration and for each group, the shape parameter `q_g` (constrained Hamiltonian Monte Carlo), the signal precision `τs_g` and the noise precision `τn` (Gamma full conditionals), then the unknown `u`: by default (`u_step = ModeApproximation()`, as in the paper) from the Gaussian approximation of its full conditional at its mode (IR algorithm), approximate for `q ≠ 2`; with `u_step = ScaleMixture()`, exactly, by a Gaussian scale mixture representation of the prior (`0 < q ≤ 2`; the shape and the signal precision of a group are then drawn jointly). Hyperparameters fixed in the formulation are not sampled: `q = Fixed()` gives the extended formulation of the paper, fixed `τn` and `τs` the standard one.

Several chains (`nchains`, 4 by default) run in parallel (tasks on the Julia threads): the first one starts from `init` (or the default starting point), the others from over-dispersed perturbations of it, or each from its own element of a vector `init`. Their agreement is measured by the rank-normalized split R̂ of each sampled hyperparameter (Vehtari et al. 2021): `sol.converged` requires `R̂ < 1.01` (with a single chain, a Geweke z-score `|z| < 2`), and `solve` warns when a test fails or when an effective sample size is below 100. Chains that depend on their starting point, which a single chain cannot reveal, are thus detected.

The pooled chains are returned in `sol.posterior`, used by #link(<api-posterior_std>)[`posterior_std`], #link(<api-posterior_covariance>)[`posterior_covariance`], #link(<api-posterior_samples>)[`posterior_samples`] and #link(<api-credible_interval>)[`credible_interval`]; `sol.u` is the posterior median. With an #link(<api-ARD>)[`ARD`] prior, the element-wise precisions are drawn from their Gamma full conditionals and `u` from its exact Gaussian full conditional: the sampler is then exact.

#calepin.elements.callout(kind: "warning")[
With estimated shapes (complete formulation), the Gaussian approximation of the full conditional of `u` can drive the shapes towards their lower bound on ill-posed problems: the components of the mode close to zero get almost zero variances, so that the draws of `u` favour small shapes at the next update of `q`, and so on. Check the chains of `q` (`sol.posterior.q`), or keep the shapes fixed (`Bayesian(prior; q = Fixed())`, extended formulation), or use the exact sampler `ScaleMixture()`, which removes this artefact.
]

*Inputs*

- `nsamples` - `Integer`: number of draws kept after the burn-in (and thinning)
- `burnin` - `Integer`: number of iterations discarded at the beginning of the chain (the step size of the HMC update is adapted during this period)
- `thin` - `Integer`: one iteration kept every `thin` iterations after the burn-in
- `nchains` - `Integer`: number of chains, run in parallel; `sol.posterior` holds `nchains × nsamples` draws
- `leapfrog` - `Integer`: number of leapfrog steps of the HMC update of the shape parameters
- `u_step` - `USampler`: draw of `u` for `Lq` priors, #link(<api-ModeApproximation>)[`ModeApproximation`] (default, MSSP 2018) or #link(<api-ScaleMixture>)[`ScaleMixture`] (exact, `0 < q ≤ 2`); not used with an `ARD` prior, whose sampler is always exact
- `rng` - `AbstractRNG`: random number generator, from which one independent generator per chain (and per frequency for frequency-by-frequency resolutions) is seeded

*Outputs*

- `alg` - `Gibbs`: algorithm, to be passed to #link(<api-solve>)[`solve`]

*Example*

```julia
#| eval: false
using Random
alg = Gibbs(nsamples = 5000, burnin = 2000, rng = Xoshiro(1))
sol = solve(prob, Bayesian(Lq(1.0); q = Fixed()), alg)
sol.u                                 # posterior median
sol.converged, sol.hyper.rhat_τs, sol.hyper.ess_τs  # convergence diagnostics (4 chains)
lo, up = credible_interval(sol)       # from the draws of the chain
sol = solve(prob, Bayesian(Lq(1.0)), alg; init = Multiplicative(Lq(1.0)))  # other starting point
sol = solve(prob, Bayesian(Lq(1.0)), Gibbs(nchains = 2); init = [Multiplicative(Lq(1.0)), Additive(Lq(2.0))])
sol = solve(prob, Bayesian(Lq(1.0); q = Fixed()), Gibbs(u_step = ScaleMixture()))  # exact draws of u
```

*References*

- M. Aucejo, O. De Smet. On a full Bayesian inference for force reconstruction problems. _Mechanical Systems and Signal Processing_, 104:36–59, 2018. #link("https://doi.org/10.1016/j.ymssp.2017.10.023")[doi:10.1016/j.ymssp.2017.10.023]
- R. M. Neal. MCMC using Hamiltonian dynamics. In _Handbook of Markov Chain Monte Carlo_, pp. 113–162. Chapman and Hall/CRC, 2011.
- J. Geweke. Evaluating the accuracy of sampling-based approaches to the calculation of posterior moments. In _Bayesian Statistics 4_, pp. 169–193. Oxford University Press, 1992.
- A. Gelman, D. B. Rubin. Inference from iterative simulation using multiple sequences. _Statistical Science_, 7(4):457–472, 1992. #link("https://doi.org/10.1214/ss/1177011136")[doi:10.1214/ss/1177011136]
- A. Vehtari, A. Gelman, D. Simpson, B. Carpenter, P.-C. Bürkner. Rank-normalization, folding, and localization: an improved R̂ for assessing convergence of MCMC. _Bayesian Analysis_, 16(2):667–718, 2021. #link("https://doi.org/10.1214/20-BA1221")[doi:10.1214/20-BA1221]
- M. West. On scale mixtures of normal distributions. _Biometrika_, 74(3):646–648, 1987. #link("https://doi.org/10.1093/biomet/74.3.646")[doi:10.1093/biomet/74.3.646]
- N. G. Polson, J. G. Scott, J. Windle. The Bayesian bridge. _Journal of the Royal Statistical Society: Series B_, 76(4):713–733, 2014. #link("https://doi.org/10.1111/rssb.12042")[doi:10.1111/rssb.12042]

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `ModeApproximation` <api-ModeApproximation>

#el("span", class: "se-api-kind se-api-kind-type")[Type]
]

```julia
#| eval: false
ModeApproximation()
```

Draw of `u` in the #link(<api-Gibbs>)[`Gibbs`] sampler as in Aucejo & De Smet (MSSP 2018, Eqs. (34)–(36)), default: Gaussian approximation of its full conditional at its mode, computed by the IR algorithm, with the precision `τn (Hᴴ H + Lᴴ D L)` of the last IR solve. Any shape, estimated or fixed; approximate for `q ≠ 2`.

*Example*

```julia
#| eval: false
alg = Gibbs(u_step = ModeApproximation())          # same as Gibbs()
```

*References*

- M. Aucejo, O. De Smet. On a full Bayesian inference for force reconstruction problems. _Mechanical Systems and Signal Processing_, 104:36–59, 2018. #link("https://doi.org/10.1016/j.ymssp.2017.10.023")[doi:10.1016/j.ymssp.2017.10.023]

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `ScaleMixture` <api-ScaleMixture>

#el("span", class: "se-api-kind se-api-kind-type")[Type]
]

```julia
#| eval: false
ScaleMixture()
```

Exact draw of `u` in the #link(<api-Gibbs>)[`Gibbs`] sampler, by data augmentation. For `0 < q ≤ 2`, the generalized Gaussian prior of each component of `L u` is a Gaussian scale mixture (West, Biometrika 1987; Polson, Scott & Windle, JRSS B 2014): `exp(-φ τs |v|^q) = ∫ exp(-σ |v|²) g(σ) dσ`, `g` being the density of a positive stable variable of index `q/2`, for real and circular complex data alike. At each iteration, after the hyperparameters (shapes included, by HMC, when estimated), one latent precision per component is drawn from its full conditional - exponentially tilted stable, `σᵢ ∝ exp(-σᵢ |vᵢ|²) g(σᵢ)` (Kanter's representation and fast rejection), inverse Gaussian for `q = 1` (Park & Casella, JASA 2008) -, then `u` from its exact Gaussian full conditional, of precision `τn (Hᴴ H + Lᴴ D L)` with `c τn Dᵢ = σᵢ` (`c = 1/2` real, `1` complex). Gaussian groups (`q = 2`) need no latent variable. When both are estimated, the shape and the signal precision of a group are drawn jointly given `u` (HMC on `q` from its full conditional with `τs` integrated out, then `τs | q, u`), and a scale move `u_g → t u_g`, `τs_g → t^(-q) τs_g` (generalized Gibbs step, Liu & Sabatti, Biometrika 2000; slice sampling of `log t`) moves them along the ridge of their posterior. The chain then samples the exact posterior of the hierarchical model, with one linear solve per iteration (no IR loop). The cost of the latent draws grows like `Σᵢ φ τs |vᵢ|^q ≈ kM/q` stable draws per group and iteration.

Requires `0 < q ≤ 2`, and `shape_bounds` within `]0, 2]` for estimated shapes: an `ArgumentError` is thrown otherwise.

*Example*

```julia
#| eval: false
alg = Gibbs(u_step = ScaleMixture(), nsamples = 5000, burnin = 1000)
sol = solve(prob, Bayesian(Groups(r1 => Lq(0.5), r2 => Lq(2.0)); q = Fixed()), alg)
sol = solve(prob, Bayesian(Lq(1.0)), alg) # complete formulation: shapes estimated
lo, up = credible_interval(sol)
```

*References*

- M. West. On scale mixtures of normal distributions. _Biometrika_, 74(3):646–648, 1987. #link("https://doi.org/10.1093/biomet/74.3.646")[doi:10.1093/biomet/74.3.646]
- N. G. Polson, J. G. Scott, J. Windle. The Bayesian bridge. _Journal of the Royal Statistical Society: Series B_, 76(4):713–733, 2014. #link("https://doi.org/10.1111/rssb.12042")[doi:10.1111/rssb.12042]
- T. Park, G. Casella. The Bayesian Lasso. _Journal of the American Statistical Association_, 103(482):681–686, 2008. #link("https://doi.org/10.1198/016214508000000337")[doi:10.1198/016214508000000337]
- M. Kanter. Stable densities under change of scale and total variation inequalities. _The Annals of Probability_, 3(4):697–707, 1975. #link("https://doi.org/10.1214/aop/1176996309")[doi:10.1214/aop/1176996309]
- M. Hofert. Efficiently sampling nested Archimedean copulas. _Computational Statistics & Data Analysis_, 55(1):57–70, 2011. #link("https://doi.org/10.1016/j.csda.2010.04.025")[doi:10.1016/j.csda.2010.04.025]
- J. S. Liu, C. Sabatti. Generalised Gibbs sampler and multigrid Monte Carlo for Bayesian computation. _Biometrika_, 87(2):353–369, 2000. #link("https://doi.org/10.1093/biomet/87.2.353")[doi:10.1093/biomet/87.2.353]

]

= Resolution

Solving a problem and inspecting its solution.

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `solve` <api-solve>

#el("span", class: "se-api-kind se-api-kind-function")[Function]
]

```julia
#| eval: false
solve(prob, formulation[, algorithm]; R = nothing, precision = false, tol = 1e-8, maxiter, init, trace = false)
```

Solve the inverse problem `prob` with the given regularization `formulation`. When the algorithm is omitted, `default_algorithm` is used.

For a space–frequency problem (block-diagonal operator), the resolution strategy depends on the regularization terms (dispatch on `sample_coupling`):

- `Lq` or `ARD` terms only: frequency-by-frequency resolution — each frequency is an independent problem with its own regularization parameter(s), hyperparameters and stopping criterion, solved in parallel;
- at least one `Lpq` term: the mixed norm couples the frequencies, the space–frequency problem is solved as a whole.

Single-frequency and space–time problems are always solved as a whole.

*Inputs*

- `prob` - `InverseProblem`: inverse problem
- `formulation` - `Formulation`: `Additive`, `Multiplicative` or `Bayesian`
- `algorithm` - `Algorithm`: resolution algorithm (`IR()` for `Additive` and `Multiplicative`, `MAP()` for `Bayesian`); optional, see `default_algorithm` (`Bayesian(ARD())` uses the element-wise algorithm)
- `R` - `Nothing`, `UniformScaling`, `Diagonal`, `AbstractVector` or `AbstractMatrix`: known noise covariance — not provided (default, equivalent to `I`), `σ²I`, the noise variances (vector, or matrix with the layout of `y`), or a full covariance (real symmetric or complex Hermitian, positive definite) for correlated measurement channels: `ny × ny` matrix of the measurement points (common to all the samples of matrix data), vector of `ns` such matrices (one per frequency), or `length(y) × length(y)` matrix of all the data in the order of `vec(y)` (not for space–frequency problems, whose frequencies would be coupled). A full matrix of the size of `y` is read as variances unless wrapped in `Symmetric` or `Hermitian`. The data fidelity is `‖y - Hu‖²_{R⁻¹}`, handled by whitening with the Cholesky factor `R = C Cᴴ`
- `precision` - `Bool`: also return the posterior precision `Τ = τn (Hᴴ H + Lᴴ D L)` of the Gaussian approximation at the solution (`sol.precision`: dense, sparse for an assembled space–frequency problem, or one `nu × nu` block per frequency for independent or block-diagonal frequencies) and the posterior model (`sol.posterior`) used by #link(<api-posterior_std>)[`posterior_std`], #link(<api-posterior_covariance>)[`posterior_covariance`], #link(<api-posterior_samples>)[`posterior_samples`] and #link(<api-credible_interval>)[`credible_interval`]. For the additive and multiplicative formulations, `τn = 1` when `R` is given (`R` is then taken as the exact noise covariance); otherwise `τn` is the most probable noise precision given `λ` at the fixed point, `τn = N / yᴴ(y - Hu)` (`sol.hyper.τn`); the signal precisions `sol.hyper.τs` follow from `λ_g = τs_g / τn`
- `tol` - `Real`: tolerance on the relative `ℓ1` variation of `u`
- `maxiter` - `Integer`: maximum number of iterations (100 by default, 200 for the element-wise algorithm of an `ARD` prior); a warning is displayed when the algorithm stops before convergence
- `init` - `Real`, `ParameterChoice`, `Formulation`, `InverseSolution` or `AbstractVector`: starting point of the algorithm, whose accepted values depend on the algorithm. `IR`, `MAP` and the element-wise algorithm start from a Tikhonov solution or from a solution already computed: `init` is the regularization parameter of the former, or the rule selecting it (`Heuristic()`, `LambdaMax()`, `LCurve()`, or any other `ParameterChoice` except `SCurve`; `Discrepancy()` and `UPRE()` require `R`); by default, the parameter choice of the formulation for `Additive` (`LCurve()` if several values of `λ` are given, `Heuristic()` for `SCurve`), `Heuristic()` for `Multiplicative`, `LCurve()` for `Bayesian` (`Heuristic()` for a sparse operator) and `LambdaMax()` for `Bayesian(ARD())`; or an `InverseSolution`, of which only `u` is used (not used by `Additive` with quadratic terms only, solved directly). #link(<api-Gibbs>)[`Gibbs`] starts from a solution: `init` is an `InverseSolution`, of which `u` and `hyper.τn` are used (frequency-by-frequency solution if the sampler runs frequency by frequency), a `Formulation` solved first on `prob`, or a vector of them (one per chain); by default, the MAP of the formulation with the shapes fixed at the values of the prior. An `InverseSolution` may come from another formulation, or from another problem with the same unknowns (same size and unit of `u`). The starting point influences the result of the non-convex problems (`q < 1`, multiplicative and Bayesian formulations): compare several ones in case of doubt; the components close to zero in a sparse starting point tend to remain so
- `trace` - `Bool`: record the residual, the penalties and the parameters at each iteration (`sol.trace`, see #link(<api-SolverTrace>)[`SolverTrace`] and #link(<api-convergenceplot>)[`convergenceplot`]); not used by `Gibbs`, whose chains are in `sol.posterior`

*Outputs*

- `sol` - `InverseSolution`: solution, regularization parameter(s), hyperparameters, convergence information and, if requested, posterior precision. For a frequency-by-frequency resolution, the quantities of each frequency are stacked as columns (`λ`: vector of length `nf`, or `G × nf` / `nu × nf` matrix; `hyper.τn`, `hyper.τs`, `hyper.q` likewise), `hyper` also contains the `iterations`, `converged` and `history` of each frequency, `iterations`/`converged`/`history` refer to the slowest frequency / all frequencies, and `precision` is a vector of `nu × nu` matrices

*Example*

```julia
#| eval: false
prob = InverseProblem(H, y)
sol = solve(prob, Multiplicative(Lq(1.0)))                         # default algorithm (IR)
sol = solve(prob, Additive(Lq(2.0); λ = GCV()); R = σ² * I)        # known noise variance
sol = solve(prob, Bayesian(Lq(1.0)); R = σ² * I, precision = true) # with posterior precision
sol = solve(prob, Multiplicative(Lq(1.0)); R = Rc)                 # full covariance of correlated channels
sol = solve(prob, Multiplicative(Lq(2.0)); init = sol)             # started from a solution already computed
sol = solve(prob, Bayesian(Lq(1.0)), Gibbs(); init = sol)          # full Bayesian inference, started from a solution
```

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `InverseSolution` <api-InverseSolution>

#el("span", class: "se-api-kind se-api-kind-type")[Type]
]

```julia
#| eval: false
InverseSolution
```

Result of #link(<api-solve>)[`solve`]. See #link(<api-posterior_std>)[`posterior_std`], #link(<api-posterior_covariance>)[`posterior_covariance`], #link(<api-posterior_samples>)[`posterior_samples`] and #link(<api-credible_interval>)[`credible_interval`] for the posterior uncertainty.

*Fields*

- `u` - `AbstractVector` or `AbstractMatrix`: reconstructed unknown (vector, or `nu × ns` matrix, with the layout of the problem)
- `λ` - `Real` or `Vector{<:Real}`: final regularization parameter(s) — always `τs_g / τn`: fixed or selected by a rule for the additive formulation, adaptive for the multiplicative ones, ratio of the estimated precisions for the Bayesian one (problem `½‖y - Hu‖²_R + Σ_g (λ_g/q_g)‖L_g u_g‖_q^q` for real data, `‖y - Hu‖²_R + Σ_g λ_g‖L_g u_g‖_q^q` for complex data)
- `hyper` - `NamedTuple`: other estimated quantities noise precision `τn` and signal precisions `τs` (one per group) for every formulation, shape parameters `q` for the Bayesian formulation
- `iterations` - `Int`: number of iterations of the outer loop
- `converged` - `Bool`: whether the stopping criterion was met
- `history` - `Vector{Float64}`: stopping criterion (relative `ℓ1` variation of `u`) at each iteration
- `precision` - `Nothing`, `Hermitian`, `SparseMatrixCSC` or `Vector{<:Hermitian}`: posterior precision `Τ = τn (Hᴴ H + Lᴴ D L)` of `vec(u)` when `solve(...; precision = true)` — dense for a dense operator, sparse for an assembled space–frequency problem, one `nu × nu` block per sample for independent or block-diagonal samples, `nothing` otherwise
- `posterior` - `Nothing`, `Posterior` or `SamplewisePosterior`: posterior model (factorization of the precision) used by #link(<api-posterior_std>)[`posterior_std`], #link(<api-posterior_covariance>)[`posterior_covariance`] and #link(<api-posterior_samples>)[`posterior_samples`]
- `weights` - `Nothing`, `SolverWeights` or `Vector{<:SolverWeights}`: weights of the last iteration, one per sample for a frequency-by-frequency resolution, `nothing` for `Gibbs` (see #link(<api-SolverWeights>)[`SolverWeights`])
- `trace` - `Nothing`, `SolverTrace` or `Vector{<:SolverTrace}`: quantities recorded at each iteration (residual, penalties, parameters) when `solve(...; trace = true)`, one trace per sample for a frequency-by-frequency resolution (see #link(<api-SolverTrace>)[`SolverTrace`] and #link(<api-convergenceplot>)[`convergenceplot`])

*Example*

```julia
#| eval: false
sol = solve(prob, Bayesian(Lq(1.0)); precision = true)
sol.u, sol.λ                  # reconstruction and regularization parameter
sol.hyper.τn, sol.hyper.q     # other estimated quantities
sol.converged, sol.iterations
posterior_std(sol)            # uses sol.posterior
```

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `SolverWeights` <api-SolverWeights>

#el("span", class: "se-api-kind se-api-kind-type")[Type]
]

```julia
#| eval: false
SolverWeights
```

Weights of the last iteration of an algorithm (field `weights` of the #link(<api-InverseSolution>)[`InverseSolution`]). The solution is that of the quadratic problem `min ‖y - Hu‖²_{R⁻¹} + ‖D^{1/2} L u‖²`: in the Bayesian point of view, each component `vᵢ` of `L u` has the Gaussian prior `N(0, 1/(τs Wᵢ))` (`τn D = τs W`), equivalent to the prior of the formulation at the solution. See #link(<api-prior_precision>)[`prior_precision`], #link(<api-prior_analysis>)[`prior_analysis`], #link(<api-filter_analysis>)[`filter_analysis`] and #link(<api-parameter_analysis>)[`parameter_analysis`].

*Fields*

- `W` - `Matrix{Float64}`: weights, with the layout of `L u` (vectorized for an assembled problem): `|v|^(q-2)` for real data and `(q/2)|v|^(q-2)` for complex data for an `Lq` term, up to the damping near zero; ones for an `ARD` prior, whose parameters are element-wise
- `λ` - `Vector{Float64}` or `Matrix{Float64}`: regularization parameters `sol.λ = τs/τn`, one per group (repeated if the parameter is common to all of them) or element-wise for an `ARD` prior

The property `D` is the matrix `D = λ W`, computed at each access.

*Example*

```julia
#| eval: false
sol = solve(prob, Multiplicative(Lq(1.0)))
sol.weights.W                                    # small where the source is, large elsewhere
1 ./ sqrt.(sol.hyper.τs .* sol.weights.W)        # standard deviations of the equivalent Gaussian prior
```

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `SolverTrace` <api-SolverTrace>

#el("span", class: "se-api-kind se-api-kind-type")[Type]
]

```julia
#| eval: false
SolverTrace
```

Quantities recorded at each iteration of an algorithm when `solve` is called with `trace = true` (field `trace` of the #link(<api-InverseSolution>)[`InverseSolution`]). See #link(<api-convergenceplot>)[`convergenceplot`]. The weights of the last iteration are in the field `weights` of the solution (#link(<api-SolverWeights>)[`SolverWeights`]).

*Fields*

- `misfit` - `Vector{Float64}`: squared residual `‖y - Hu‖²_{R⁻¹}` at the end of each iteration
- `penalty` - `Matrix{Float64}`: regularization terms `R_g(L_g u_g)` of the groups (rows) at the end of each iteration (columns); `‖L_g u_g‖²` for an `ARD` prior
- `λ` - `Matrix{Float64}`: regularization parameter(s) used at each iteration (columns): a single row for a common parameter, one row per group otherwise; for an `ARD` prior, minimum, median and maximum of the element-wise parameters
- `τn` - `Vector{Float64}`: noise precision (Bayesian formulation only, empty otherwise)
- `τs` - `Matrix{Float64}`: signal precisions (Bayesian formulation only), with the same rows as `λ`
- `q` - `Matrix{Float64}`: shape parameters of the groups (Bayesian formulation with `Lq` terms only)

*Example*

```julia
#| eval: false
sol = solve(prob, Multiplicative(Lq(1.0)); trace = true)
sol.trace.λ       # adaptive regularization parameter at each iteration
sol.trace.misfit  # squared residual
```

]

= Uncertainty quantification

Posterior quantities of a solution obtained with `solve(...; precision = true)` (Gaussian approximation) or with `Gibbs()` (Markov chains).

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `posterior_std` <api-posterior_std>

#el("span", class: "se-api-kind se-api-kind-function")[Function]
]

```julia
#| eval: false
posterior_std(sol)
```

Posterior standard deviation of each entry of the solution: square root of the diagonal of the posterior covariance `Τ⁻¹`, obtained from its diagonal blocks (block solves, see #link(<api-posterior_covariance>)[`posterior_covariance`]) — `Τ⁻¹` is never formed. For the full Bayesian inference (#link(<api-Gibbs>)[`Gibbs`]), empirical standard deviation of the chains.

*Inputs*

- `sol` - `InverseSolution`: solution obtained with `solve(...; precision = true)`, or with `Gibbs()`

*Outputs*

- `σ` - `Array{<:Real}`: standard deviations, with the layout of `sol.u`

*Example*

```julia
#| eval: false
sol = solve(prob, Bayesian(Lq(1.0)); R = σ² * I, precision = true)
σu = posterior_std(sol) # same size as sol.u
```

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `posterior_covariance` <api-posterior_covariance>

#el("span", class: "se-api-kind se-api-kind-function")[Function]
]

```julia
#| eval: false
posterior_covariance(sol; full = false)
```

Posterior covariance `Τ⁻¹` of the solution, computed from the factorization of the precision. For the full Bayesian inference (#link(<api-Gibbs>)[`Gibbs`]), empirical covariance of the chains.

- `full = false`: marginal covariances of the samples (frequencies or time steps), i.e. the `nu × nu` diagonal blocks `Σ_jj` of the covariance of `vec(u)`. Each block is obtained by applying `A⁻¹` to the `nu` corresponding columns of the identity (block solves with the factorization of the solver: normal equations, Woodbury identity, sparse Cholesky), so that the `n × n` covariance is never formed;
- `full = true`: covariance of `vec(u)`, `(nu·ns) × (nu·ns)`, with the correlations between samples (sparse block-diagonal matrix when the samples are independent or block-diagonal).

*Inputs*

- `sol` - `InverseSolution`: solution obtained with `solve(...; precision = true)`
- `full` - `Bool`: full covariance instead of the marginal blocks

*Outputs*

- `Σ` - `Hermitian` (single sample, or `full = true`), `Vector{<:Hermitian}` (one block per sample) or `SparseMatrixCSC` (`full = true`, independent samples)

*Example*

```julia
#| eval: false
sol = solve(prob, Bayesian(Lq(1.0)); R = σ² * I, precision = true)
Σ = posterior_covariance(sol)
sqrt.(diag(Σ)) ≈ posterior_std(sol) # true
```

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `posterior_samples` <api-posterior_samples>

#el("span", class: "se-api-kind se-api-kind-function")[Function]
]

```julia
#| eval: false
posterior_samples(sol, nsamples = nothing; rng = Random.default_rng())
```

For the full Bayesian inference (#link(<api-Gibbs>)[`Gibbs`]), the samples are the draws of the Markov chain (after burn-in): all of them by default, or `nsamples` evenly spaced draws.

Otherwise, samples of the Gaussian approximation of the posterior `N(u, Τ⁻¹)` (circular complex normal for complex unknowns), with `Τ = τn A`, `A = Hᴴ H + Lᴴ D L`. The sampler is chosen by dispatch on the factorization of `A` used by the solver:

- Cholesky factor `A = Cᴴ C` available (normal equations, sparse Cholesky): *standard sampling* `u_sample = u + C⁻¹ z / √τn`, `z ~ N(0, I)` — one triangular solve per sample (`C⁻¹ C⁻ᴴ = A⁻¹`; with a lower factor `A = L Lᴴ`, this reads `L⁻ᴴ z`);
- Woodbury identity (under-determined problems, no Cholesky factor of `A`): *perturbation–optimization* (Papandreou & Yuille, NIPS 2010; Orieux et al., IEEE SPL 2012), with `ε₁ ~ N(0, I)`, `ε₂ ~ N(0, I)` of the sizes of the data and of `L u`,
  ```
  u_sample = u + A⁻¹ (Hᴴ ε₁ + Lᴴ D^{1/2} ε₂) / √τn,
  ```
  whose covariance is `A⁻¹ (Hᴴ H + Lᴴ D L) A⁻¹ / τn = Τ⁻¹`, at the cost of one application of `A⁻¹` (Woodbury) per sample, without forming nor factorizing the `n × n` matrix `A`.

Both give exact samples of `N(u, Τ⁻¹)`; the joint samples keep the correlations between frequencies or time steps (block-diagonal problems are sampled block by block).

*Inputs*

- `sol` - `InverseSolution`: solution obtained with `solve(...; precision = true)`, or with `Gibbs()`
- `nsamples` - `Nothing` or `Integer`: number of samples — by default 10\_000 for the Gaussian approximation, the whole chain for `Gibbs()`
- `rng` - `AbstractRNG`: random number generator

*Outputs*

- `X` - `Array`: samples, of size `(size(sol.u)..., nsamples)`

*Example*

```julia
#| eval: false
using Random
sol = solve(prob, Bayesian(Lq(1.0)); R = σ² * I, precision = true)
X = posterior_samples(sol, 500; rng = Xoshiro(1)) # size (size(sol.u)..., 500)
```

*References*

- G. Papandreou, A. L. Yuille. Gaussian sampling by local perturbations. In _Advances in Neural Information Processing Systems 23 (NIPS 2010)_, pp. 1858–1866, 2010.
- F. Orieux, O. Féron, J.-F. Giovannelli. Sampling high-dimensional Gaussian distributions for general linear inverse problems. _IEEE Signal Processing Letters_, 19(5):251–254, 2012. #link("https://doi.org/10.1109/LSP.2012.2189104")[doi:10.1109/LSP.2012.2189104]

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `credible_interval` <api-credible_interval>

#el("span", class: "se-api-kind se-api-kind-function")[Function]
]

```julia
#| eval: false
credible_interval(sol; level = 0.95, nsamples = nothing, rng = Random.default_rng())
```

Bayesian credible interval of each entry of the solution, estimated by sampling the posterior (#link(<api-posterior_samples>)[`posterior_samples`]): empirical quantiles `(1 - level)/2` and `(1 + level)/2` of the samples, entry by entry. For complex unknowns, the quantiles are computed separately on the real and imaginary parts.

*Inputs*

- `sol` - `InverseSolution`: solution obtained with `solve(...; precision = true)`, or with `Gibbs()`
- `level` - `Real`: credibility level, in `]0, 1[`
- `nsamples` - `Nothing` or `Integer`: number of samples (see #link(<api-posterior_samples>)[`posterior_samples`]: 10\_000 for the Gaussian approximation, the whole chain for `Gibbs()` by default)
- `rng` - `AbstractRNG`: random number generator

*Outputs*

- `lower` - `Array`: lower bounds, with the layout of `sol.u` (complex for complex unknowns: `real(lower) ≤ real(u)`, `imag(lower) ≤ imag(u)`)
- `upper` - `Array`: upper bounds, with the layout of `sol.u`

*Example*

```julia
#| eval: false
sol = solve(prob, Bayesian(Lq(1.0)); R = σ² * I, precision = true)
lo, up = credible_interval(sol; level = 0.9)
count(lo .<= uref .<= up) # reference values inside the intervals (real data)
```

]

= Ill-posedness

Discrete Picard condition and conditioning of a problem, independent of the regularization.

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `ill_posedness` <api-ill_posedness>

#el("span", class: "se-api-kind se-api-kind-function")[Function]
]

```julia
#| eval: false
ill_posedness(prob; R = nothing, window = 5, τ = 2)
ill_posedness(H, y; R = nothing, window = 5, τ = 2)
```

Indicators of the ill-posedness of the linear inverse problem `y = H u + n`, computed from the singular value decomposition `H = Σᵢ σᵢ vᵢ wᵢᴴ` and the Fourier coefficients of the data `βᵢ = |vᵢᴴ y|`, whose least-squares solution reads `u_LS = Σᵢ (vᵢᴴ y / σᵢ) wᵢ`.

*Discrete Picard condition.* Writing `vᵢᴴ y = vᵢᴴ H u + vᵢᴴ n`, the coefficients of the exact data `|vᵢᴴ H u| = σᵢ |wᵢᴴ u|` decay with the singular values, whereas those of the noise stay at the level `η = √E[|vᵢᴴ n|²]`. A meaningful solution can only be recovered if the exact coefficients decay _faster_ than the singular values (discrete Picard condition); the components below the noise level must be filtered out by the regularization. The function returns:

- the noise level `η`: `1` when the noise covariance `R` is given (the problem is whitened, so that `E[|vᵢᴴ n|²] = 1` for real and circular complex noise); otherwise it is estimated from the part of the data outside the range of `H` when `ny > rank(H)`, `η² = (‖y‖² - Σᵢ βᵢ²) / (ny - rank(H))`, or else from the RMS value of the last quarter of the coefficients (assumed dominated by the noise);
- the Picard index `k`: number of leading components whose coefficients, smoothed by a moving geometric mean over `window` components (`β̄ᵢ`), exceed `τ η`;
- the Picard slope `b`, from the fit `log β̄ᵢ ≈ a + b log σᵢ` over these `k` components: the coefficients decay as `σᵢᵇ`, and the condition holds for `b > 1`.

*Other indicators.* Condition number `σ₁ / σ_min`, numerical rank, dimension of the null space (unknown components invisible in the data, e.g. underdetermined problems), polynomial decay rate `α` of the singular values (`σᵢ ≈ σ₁ i^(-α)`) and the resulting classification of the problem: mildly (`α ≤ 1`), moderately (`α > 1`) or severely ill-posed (faster, exponential decay).

The problem is analyzed as the solver sees it: whitened by `R` (same values as the keyword `R` of #link(<api-solve>)[`solve`]), one analysis per sample for a block-diagonal space–frequency problem, a single one for a space–time or assembled problem (an assembled sparse operator is converted to a dense matrix: the SVD costs `O(ny nu min(ny, nu))`). The indicators do not depend on the regularization.

*Inputs*

- `prob` - `InverseProblem`: problem to analyze
- `H`, `y` - `AbstractMatrix`, `AbstractVector`: forward operator and data of a single system (same as `ill_posedness(InverseProblem(H, y))`)
- `R` - noise covariance, as in #link(<api-solve>)[`solve`] (`nothing`: unknown, the noise level is estimated)
- `window` - `Integer`: width of the moving geometric mean of the coefficients (odd, `1` for no smoothing)
- `τ` - `Real`: threshold, in units of the noise level, above which a component emerges from the noise

*Outputs*

- `ip` - #link(<api-IllPosedness>)[`IllPosedness`] (single system) or `Vector{IllPosedness}` (one per sample of a block-diagonal problem)

*Example*

```julia
#| eval: false
ip = ill_posedness(InverseProblem(H, y); R = σ² * I)
ip.picard_satisfied, ip.picard_index, ip.condition_number
# Picard plot: ip.σ, ip.β and ip.βm ./ ip.σ against the index, on a log scale
```

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `IllPosedness` <api-IllPosedness>

#el("span", class: "se-api-kind se-api-kind-type")[Type]
]

```julia
#| eval: false
IllPosedness
```

Result of #link(<api-ill_posedness>)[`ill_posedness`] for one linear system `y = H u + n` (the whitened one when the noise covariance is given).

*Fields*

- `σ` - `Vector{Float64}`: singular values of `H`, in decreasing order (`min(ny, nu)` values)
- `β` - `Vector{Float64}`: Fourier coefficients of the data `|vᵢᴴ y|`, `vᵢ` being the left singular vectors
- `βm` - `Vector{Float64}`: coefficients smoothed by a moving geometric mean (window `window`)
- `noise_level` - `Float64`: noise level `η` of the coefficients, RMS value of `|vᵢᴴ n|` (`1` when the noise covariance is given, estimated otherwise)
- `noise_estimated` - `Bool`: whether `η` has been estimated from the data
- `picard_index` - `Int`: number `k` of leading components whose smoothed coefficient `β̄ᵢ` exceeds `τ η`, i.e. that emerge from the noise — the components that a regularization can recover
- `picard_slope` - `Float64`: slope `b` of the least-squares fit `log β̄ᵢ ≈ a + b log σᵢ` over the `k` first components (`NaN` if `k < 3`); the coefficients decay as `σᵢᵇ`
- `picard_satisfied` - `Bool`: discrete Picard condition, `b > 1`: above the noise level, the coefficients decay faster than the singular values
- `condition_number` - `Float64`: `σ₁ / σ_min` (`Inf` for a singular operator)
- `numerical_rank` - `Int`: number of singular values above `max(ny, nu) eps σ₁`
- `nullity` - `Int`: dimension of the null space, `nu - numerical_rank`: components of the unknown that do not affect the data at all
- `decay_rate` - `Float64`: degree `α` of the polynomial decay `σᵢ ≈ σ₁ i^(-α)` (least-squares fit over the numerical rank)
- `severity` - `Symbol`: `:mild` (`α ≤ 1`), `:moderate` (`α > 1`) or `:severe` (the singular values decay faster than polynomially: an exponential `σᵢ ≈ σ₁ e^(-μ i)` fits better)

*Example*

```julia
#| eval: false
ip = ill_posedness(prob; R = σ² * I)
ip.condition_number, ip.numerical_rank, ip.severity
ip.picard_satisfied, ip.picard_index
```

]

= Visualization

Plots, provided by the Makie extension of the package: load a Makie backend first, e.g. `using CairoMakie`.

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `solutionplot` <api-solutionplot>

#el("span", class: "se-api-kind se-api-kind-function")[Function]
]

```julia
#| eval: false
solutionplot(sols...; coords = nothing, samples = nothing, sample = nothing, points = nothing, component = nothing, reference = nothing, interval = nothing, nsamples = nothing, quantity = "u", figure = (;), axis = (;), legend = true, kwargs...)
```

Display one or several solutions. The nature of the unknown is given by the coordinates of its points (rows of `u`: positions, or instants of a single force) and of its samples (columns of `u`: frequencies or instants):

- vector `u`, vector `coords`: curve;
- vector `u`, `n × 2` or `n × 3` matrix `coords`: colored points of the plane or of the space;
- matrix `u`: map points × samples; curves along the samples with `points = [i, j]` (one panel per point); curve along the points, or colored points if `coords` is a matrix, with `sample = j`.

The curves of several solutions are superimposed; the maps and the clouds of points are drawn side by side with a common color range.

Requires Makie: load a backend first, e.g. `using CairoMakie`.

*Inputs*

- `sols` - `InverseSolution`, array (e.g. `sol.weights.W`) or pairs `"name" => solution`
- `coords` - `Nothing`, `AbstractVector` or `AbstractMatrix`: coordinates of the points (one row per point for a matrix), by default their indices
- `samples` - `Nothing` or `AbstractVector`: frequencies or instants, by default the indices of the samples
- `sample` - `Nothing` or `Integer`: index of the sample displayed (required for a matrix `u` with a matrix `coords`)
- `points` - `Nothing`, `Integer` or vector of `Integer`: indices of the points whose curves along the samples are displayed
- `component` - `Function` or tuple of functions (one row of panels each): `real`, `imag`, `abs`, `angle`, or any real function of the entries; by default `abs` for complex solutions, the values themselves for real ones
- `reference` - `Nothing`, `InverseSolution` or array: reference solution (dashed line, or first map)
- `interval` - `Nothing` or `Real`: credibility level of a band around the curves, e.g. `0.95`. It is computed with the quantiles of `component` applied to the posterior samples, for the solutions which have a posterior (`precision = true` or #link(<api-Gibbs>)[`Gibbs`]); not defined for `angle`
- `nsamples` - `Nothing` or `Integer`: number of posterior samples used for the band (see #link(<api-posterior_samples>)[`posterior_samples`])
- `quantity` - `String`: name of the unknown in the labels
- `figure`, `axis` - `NamedTuple`: attributes of the `Figure` and of all the `Axis` (e.g. `xlabel`)
- `legend` - `Bool`: legend, or color bar
- `kwargs...`: attributes of the heatmaps or of the points (`colormap`, `colorrange`, `markersize`…)

*Outputs*

- `fig` - `Makie.Figure`

*Example*

```julia
#| eval: false
using CairoMakie
solutionplot("Tikhonov" => s1, "ℓ1" => s2; coords = x, reference = uref, axis = (; xlabel = "Position (m)"))
solutionplot(sol; coords = x, component = (real, imag), interval = 0.95)          # credible band
solutionplot(sol; coords = x, samples = freqs)                                    # map
solutionplot(sol; samples = freqs, points = [3, 12])                              # spectra of two points
solutionplot(sol; coords = [x y], sample = 10)                                    # field on a surface
solutionplot(sol.weights.W; coords = x, quantity = "W", axis = (; yscale = log10))  # weights of the last iteration
```

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `solutionplot!` <api-solutionplot-bang>

#el("span", class: "se-api-kind se-api-kind-function")[Function]
]

```julia
#| eval: false
solutionplot!(ax, sols...; coords = nothing, samples = nothing, sample = nothing, points = nothing, component = nothing, reference = nothing, interval = nothing, nsamples = nothing, kwargs...)
```

Draw solutions (see #link(<api-solutionplot>)[`solutionplot`]) in an existing Makie `Axis` (`Axis3` for points of the space): a single component, a single point, and a single solution for a map or a cloud of points. The curves carry labels, for `axislegend(ax)` or `Legend(fig[...], ax)`.

*Inputs*

- `ax` - `Makie.Axis` or `Makie.Axis3`: target axis
- the other arguments are those of #link(<api-solutionplot>)[`solutionplot`]

*Outputs*

- `ax` - the target axis

*Example*

```julia
#| eval: false
using CairoMakie
fig = Figure()
ax = Axis(fig[1, 1], xlabel = "Position (m)", ylabel = "|u| (N)")
solutionplot!(ax, "Tikhonov" => s1, "ℓ1" => s2; coords = x, component = abs)
axislegend(ax)
fig
```

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `lcurveplot` <api-lcurveplot>

#el("span", class: "se-api-kind se-api-kind-function")[Function]
]

```julia
#| eval: false
lcurveplot(pa::ParameterAnalysis; solution = true, figure = (;), axis = (;), legend = true)
lcurveplot(prob[, sol]; rules, prior, R, sample, npoints, λrange, kwargs...)
```

L-curve of an inverse problem: solution norm `‖W^{1/2} L u‖²` against the residual `‖y - Hu‖²` for all the values of the regularization parameter, on logarithmic scales, with one marker per parameter choice rule and a circle on the solution given. The rules without solution are listed in the subtitle. See #link(<api-parameter_analysis>)[`parameter_analysis`] for the computation, and for the meaning of the curve with and without solution.

A rule placing its marker on the vertical part of the curve under-regularizes (the residual no longer decreases, the solution norm explodes), on the horizontal part it over-regularizes.

Requires Makie: load a backend first, e.g. `using CairoMakie`.

*Inputs*

- `pa` - #link(<api-ParameterAnalysis>)[`ParameterAnalysis`]: result of #link(<api-parameter_analysis>)[`parameter_analysis`]
- `prob`, `sol` - `InverseProblem` and, possibly, `InverseSolution`: problem to analyze, with the keywords `rules`, `prior`, `R`, `sample`, `npoints` and `λrange` of #link(<api-parameter_analysis>)[`parameter_analysis`]
- `solution` - `Bool`: circle on the solution of the analysis
- `figure`, `axis` - `NamedTuple`: attributes of the `Figure` and of the `Axis`
- `legend` - `Bool`: legend with the selected parameters

*Outputs*

- `fig` - `Makie.Figure`

*Example*

```julia
#| eval: false
using CairoMakie
lcurveplot(prob; rules = (LCurve(), GCV(), Discrepancy()), R = σ² * I)     # Tikhonov regularization
sol = solve(prob, Additive(Lq(1.0); λ = GCV()))
lcurveplot(prob, sol)                                                      # weighted problem of the last iteration
```

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `lcurveplot!` <api-lcurveplot-bang>

#el("span", class: "se-api-kind se-api-kind-function")[Function]
]

```julia
#| eval: false
lcurveplot!(ax, pa::ParameterAnalysis; solution = true)
lcurveplot!(ax, prob[, sol]; rules, prior, R, sample, npoints, λrange, solution = true)
```

Draw the L-curve (see #link(<api-lcurveplot>)[`lcurveplot`]) in an existing Makie `Axis`; its scales are set to `log10`. The curve and the markers carry labels, for `axislegend(ax)` or `Legend(fig[...], ax)`.

*Inputs*

- `ax` - `Makie.Axis`: target axis
- `pa`, or `prob` and `sol`, `solution` - see #link(<api-lcurveplot>)[`lcurveplot`]

*Outputs*

- `ax` - `Makie.Axis`

*Example*

```julia
#| eval: false
using CairoMakie
fig = Figure()
lcurveplot!(Axis(fig[1, 1]), prob; rules = GCV())
fig
```

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `criterionplot` <api-criterionplot>

#el("span", class: "se-api-kind se-api-kind-function")[Function]
]

```julia
#| eval: false
criterionplot(pa::ParameterAnalysis; figure = (;), axis = (;), legend = true)
criterionplot(prob[, sol]; rules, prior, R, sample, npoints, λrange, kwargs...)
```

Criterion of the parameter choice rules as a function of `λ`, one panel per rule: curve of the criterion with its natural sign (a curvature is maximized), selected parameter (dashed vertical line), level to be reached for `Discrepancy` and `SCurve` (dashed horizontal line) and parameter of the solution given (dotted vertical line). The subtitle gives the selected parameter, tells that it is a bound of the search interval of #link(<api-solve>)[`solve`] (the optimum may lie outside), or that the rule has no solution. The vertical scale is logarithmic for the positive criteria covering more than two decades.

The shape of the curve tells how reliable the choice is: a sharp optimum determines `λ`, a flat one leaves it undetermined over several decades, and a monotone criterion has no solution. See #link(<api-parameter_analysis>)[`parameter_analysis`].

Requires Makie: load a backend first, e.g. `using CairoMakie`.

*Inputs*

- `pa` - #link(<api-ParameterAnalysis>)[`ParameterAnalysis`], or `prob` and `sol` with the keywords of #link(<api-parameter_analysis>)[`parameter_analysis`] (see #link(<api-lcurveplot>)[`lcurveplot`])
- `figure`, `axis` - `NamedTuple`: attributes of the `Figure` and of all the `Axis`
- `legend` - `Bool`: legend below the panels

*Outputs*

- `fig` - `Makie.Figure`

*Example*

```julia
#| eval: false
using CairoMakie
criterionplot(prob; rules = (GCV(), LCurve(), UPRE(), Discrepancy()), R = σ² * I)
```

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `filterplot` <api-filterplot>

#el("span", class: "se-api-kind se-api-kind-function")[Function]
]

```julia
#| eval: false
filterplot(fa::FilterAnalysis; effective = true, label = "Filter factors", color = nothing, figure = (;), axis = (;), legend = true)
filterplot(prob, sol; R = nothing, sample = nothing, kwargs...)
```

Filter factors of a solution against the index of the (generalized) singular components: 1 for a component of the data kept by the regularization, 0 for a component filtered out. The dotted line is their sum, the effective number of parameters of the solution. See #link(<api-filter_analysis>)[`filter_analysis`].

Requires Makie: load a backend first, e.g. `using CairoMakie`.

*Inputs*

- `fa` - #link(<api-FilterAnalysis>)[`FilterAnalysis`]: result of #link(<api-filter_analysis>)[`filter_analysis`]
- `prob`, `sol` - `InverseProblem` and `InverseSolution`, with the keywords `R` and `sample` of #link(<api-filter_analysis>)[`filter_analysis`]
- `effective` - `Bool`: draw the effective number of parameters
- `label` - `String`: label of the curve
- `color`: color of the curve, by default the next one of the palette
- `figure`, `axis` - `NamedTuple`: attributes of the `Figure` and of the `Axis`
- `legend` - `Bool`: legend below the axis

*Outputs*

- `fig` - `Makie.Figure`

*Example*

```julia
#| eval: false
using CairoMakie
sol = solve(prob, Multiplicative(Lq(1.0)))
filterplot(prob, sol)
```

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `filterplot!` <api-filterplot-bang>

#el("span", class: "se-api-kind se-api-kind-function")[Function]
]

```julia
#| eval: false
filterplot!(ax, fa::FilterAnalysis; effective = true, label = "Filter factors", color = nothing)
filterplot!(ax, prob, sol; R = nothing, sample = nothing, kwargs...)
```

Draw the filter factors of a solution (see #link(<api-filterplot>)[`filterplot`]) in an existing Makie `Axis`. Successive calls in the same axis use the successive colors of the palette, to compare solutions.

*Inputs*

- `ax` - `Makie.Axis`: target axis
- `fa`, or `prob` and `sol`, `effective`, `label`, `color` - see #link(<api-filterplot>)[`filterplot`]

*Outputs*

- `ax` - `Makie.Axis`

*Example*

```julia
#| eval: false
using CairoMakie
fig = Figure()
ax = Axis(fig[1, 1], xlabel = "Component i", ylabel = "Filter factor")
filterplot!(ax, prob, sol_tikhonov; label = "Tikhonov")
filterplot!(ax, prob, sol_l1; label = "ℓ1")
axislegend(ax)
fig
```

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `convergenceplot` <api-convergenceplot>

#el("span", class: "se-api-kind se-api-kind-function")[Function]
]

```julia
#| eval: false
convergenceplot(sol; sample = nothing, groups = nothing, figure = (;), axis = (;), legend = true)
```

Convergence of an iterative algorithm: stopping criterion (relative variation of `u`) at each iteration and, if the solution was obtained with `trace = true`, residual, regularization terms, regularization parameters and, for the Bayesian formulation, precisions `τn` (when it is estimated) and `τs` and shape parameters `q`, one curve per group. The element-wise parameters of an `ARD` prior are represented by their minimum, median and maximum, and so are the parameters of more than 5 groups, unless `groups` selects some of them. See #link(<api-SolverTrace>)[`SolverTrace`].

For a problem solved frequency by frequency, the stopping criteria of all the samples are displayed, or all the panels for the one selected by `sample`.

Requires Makie: load a backend first, e.g. `using CairoMakie`.

*Inputs*

- `sol` - `InverseSolution`: solution of an iterative algorithm (see #link(<api-chainplot>)[`chainplot`] for the #link(<api-Gibbs>)[`Gibbs`] sampler)
- `sample` - `Nothing` or `Integer`: sample of a problem solved frequency by frequency
- `groups` - `Nothing`, `Integer` or vector of `Integer`: groups displayed (one curve each); without effect on the element-wise parameters of an `ARD` prior
- `figure`, `axis` - `NamedTuple`: attributes of the `Figure` and of all the `Axis`
- `legend` - `Bool`: legend of the groups below the panels

*Outputs*

- `fig` - `Makie.Figure`

*Example*

```julia
#| eval: false
using CairoMakie
sol = solve(prob, Bayesian(Lq(1.0)); trace = true)
convergenceplot(sol)
```

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `chainplot` <api-chainplot>

#el("span", class: "se-api-kind se-api-kind-function")[Function]
]

```julia
#| eval: false
chainplot(sol; sample = nothing, parameters = (:τn, :τs, :q), groups = nothing, figure = (;), axis = (;), legend = true)
```

Markov chains of the hyperparameters sampled by the #link(<api-Gibbs>)[`Gibbs`] algorithm: draws of each chain (left) and corresponding marginal densities (right), one row per hyperparameter. The titles give the convergence diagnostics, rank-normalized split R̂ (`R-hat`) and bulk effective sample size (`ESS`), those of `sol.hyper`. The fixed hyperparameters are not displayed, and the precisions `τs` are in decimal logarithm for an `ARD` prior, or when their draws cover more than three decades.

Well-mixed chains are superimposed and have the same density (R̂ \< 1.01); separated chains, or chains drifting slowly, have not reached the posterior distribution.

Requires Makie: load a backend first, e.g. `using CairoMakie`.

*Inputs*

- `sol` - `InverseSolution`: solution obtained with #link(<api-Gibbs>)[`Gibbs`]
- `sample` - `Nothing` or `Integer`: sample of a problem solved frequency by frequency (required in this case)
- `parameters` - `Symbol` or tuple of `Symbol`: hyperparameters displayed, among `:τn`, `:τs` and `:q`
- `groups` - `Nothing`, `Integer` or vector of `Integer`: groups displayed, by default all of them up to 4 groups, and the 4 ones of largest R̂ (the least converged) beyond. For an `ARD` prior: components of `L u`, by default the 3 ones of smallest precision (the most active). A note above the panels tells when a part of the groups or components is displayed
- `figure`, `axis` - `NamedTuple`: attributes of the `Figure` and of the `Axis` of the chains
- `legend` - `Bool`: legend of the chains

*Outputs*

- `fig` - `Makie.Figure`

*Example*

```julia
#| eval: false
using CairoMakie
sol = solve(prob, Bayesian(Lq(1.0)), Gibbs())
chainplot(sol)
chainplot(sol; parameters = :q)
```

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `priorplot` <api-priorplot>

#el("span", class: "se-api-kind se-api-kind-function")[Function]
]

```julia
#| eval: false
priorplot(sol; sample = nothing, groups = nothing, points = nothing, quantity = nothing, figure = (;), axis = (;), legend = true)
priorplot(pa::PriorAnalysis; kwargs...)
```

Prior distribution of the components `v` of `L u` at the solution, one row per group (see #link(<api-prior_analysis>)[`prior_analysis`]):

- left: density of the generalized Gaussian prior of the group (parameters `τs` and `q` in the title), and equivalent Gaussian densities of some components, defined by the weights of the last iteration. The dotted lines are the moduli of these components in the solution. The densities (in the complex plane for complex data) are functions of the modulus, on logarithmic scales, where a Gaussian law is a plateau that falls beyond its standard deviation;
- right: standard deviation of the equivalent Gaussian prior of all the components, and modulus of the components.

An `ARD` prior and a mixed norm `Lpq` have no density common to the components of a group: only the equivalent Gaussian laws are displayed.

Requires Makie: load a backend first, e.g. `using CairoMakie`.

*Inputs*

- `sol` - `InverseSolution`: solution of any algorithm except #link(<api-Gibbs>)[`Gibbs`], or `pa`, result of #link(<api-prior_analysis>)[`prior_analysis`]
- `sample` - `Nothing` or `Integer`: sample displayed, required if there are several ones
- `groups` - `Nothing`, `Integer` or vector of `Integer`: groups displayed, by default all of them up to 4 groups, and the 4 ones containing the largest components beyond
- `points` - `Nothing`, `Integer` or vector of `Integer`: components of `L u` whose equivalent Gaussian density is drawn, by default the largest one of each group and the median one
- `quantity` - `String`: name of the components in the labels, by default `"u"` without smoothing operator (`L = I`) and `"Lu"` otherwise
- `figure`, `axis` - `NamedTuple`: attributes of the `Figure` and of the `Axis` of the densities
- `legend` - `Bool`: legends

*Outputs*

- `fig` - `Makie.Figure`

*Example*

```julia
#| eval: false
using CairoMakie
sol = solve(prob, Bayesian(Lq(1.0)))
priorplot(sol)
priorplot(sol; points = [9, 10, 20])
```

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `picardplot` <api-picardplot>

#el("span", class: "se-api-kind se-api-kind-function")[Function]
]

```julia
#| eval: false
picardplot(ip::IllPosedness; components = :rank, smoothed = true, figure = (;), axis = (;), legend = true)
picardplot(prob::InverseProblem; R = nothing, window = 5, τ = 2, sample = nothing, kwargs...)
picardplot(H, y; R = nothing, kwargs...)
```

Picard plot of an inverse problem: singular values `σᵢ` of the (whitened) operator, Fourier coefficients of the data `βᵢ = |vᵢᴴ y|` and ratio `β̄ᵢ / σᵢ` of the smoothed coefficients to the singular values (field `βm` of the analysis), against the index `i` (integer ticks), on a logarithmic scale, with the noise level `η` (dashed line) and the Picard index (dotted line). See #link(<api-ill_posedness>)[`ill_posedness`] for the computation of these quantities.

The discrete Picard condition holds when, above the noise level, the coefficients `βᵢ` decay faster than the singular values, i.e. when the ratio `β̄ᵢ / σᵢ` decreases; the components beyond the Picard index are dominated by the noise. The title summarizes the analysis: Picard index, Picard slope and condition number.

Requires Makie: load a backend first, e.g. `using CairoMakie`.

*Inputs*

- `ip` - `IllPosedness`: result of #link(<api-ill_posedness>)[`ill_posedness`]
- `prob` - `InverseProblem`, or `H`, `y`: problem to analyze, with the keywords `R`, `window` and `τ` of #link(<api-ill_posedness>)[`ill_posedness`]; `sample` selects the frequency of a block-diagonal space–frequency problem (one analysis per sample)
- `components` - `:rank` (components up to the numerical rank, default), `:all`, or an `Integer`: number of components displayed
- `smoothed` - `Bool`: ratio computed with the smoothed coefficients `β̄ᵢ` (default) or the raw ones `βᵢ`
- `figure`, `axis` - `NamedTuple`: attributes of the `Figure` and of the `Axis`
- `legend` - `Bool`: legend below the axis

*Outputs*

- `fig` - `Makie.Figure`

*Example*

```julia
#| eval: false
using CairoMakie
ip = ill_posedness(prob; R = σ² * I)
picardplot(ip)
```

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `picardplot!` <api-picardplot-bang>

#el("span", class: "se-api-kind se-api-kind-function")[Function]
]

```julia
#| eval: false
picardplot!(ax, ip::IllPosedness; components = :rank, smoothed = true, noise = true, index = true,
            noisecolor = :gray50, indexcolor = :gray50)
```

Draw the Picard plot of `ip` (see #link(<api-picardplot>)[`picardplot`]) in an existing Makie `Axis`; its `y` scale is set to `log10` if it is not already logarithmic. The curves carry labels, so that `axislegend(ax)` or `Legend(fig[...], ax)` builds the legend.

*Inputs*

- `ax` - `Makie.Axis`: target axis
- `ip` - `IllPosedness`: result of #link(<api-ill_posedness>)[`ill_posedness`]
- `components`, `smoothed` - see #link(<api-picardplot>)[`picardplot`]
- `noise` - `Bool`: draw the noise level `η`
- `index` - `Bool`: draw the Picard index
- `noisecolor`, `indexcolor`: colors of these two lines

*Outputs*

- `ax` - `Makie.Axis`

*Example*

```julia
#| eval: false
using CairoMakie
fig = Figure()
ax = Axis(fig[1, 1], yscale = log10, title = "Picard plot")
picardplot!(ax, ill_posedness(prob; R = σ² * I))
fig
```

]

= Analysis of the regularization

Quantities displayed by `lcurveplot`, `criterionplot`, `filterplot` and `priorplot`, available without Makie.

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `parameter_analysis` <api-parameter_analysis>

#el("span", class: "se-api-kind se-api-kind-function")[Function]
]

```julia
#| eval: false
parameter_analysis(prob; rules = (LCurve(), GCV(), BayesEstimator()), prior = Lq(2.0), R = nothing, sample = nothing, npoints = 200, λrange = nothing)
parameter_analysis(prob, sol; rules, R = nothing, sample = nothing, npoints = 200, λrange = nothing)
```

Residual, solution norm and criteria of the parameter choice rules as functions of the regularization parameter `λ`, and parameters selected by the rules. See #link(<api-lcurveplot>)[`lcurveplot`] and #link(<api-criterionplot>)[`criterionplot`].

Without solution, the analysis is that of the (generalized) Tikhonov regularization `‖y - Hu‖² + λ ‖Lu‖²`, `L` being the operator of `prior`. For the other terms, the criteria depend on the weights of the iteratively reweighted algorithm: given a solution, the analysis is that of the weighted problem of the last iteration. If the solution has several parameters (one per group, `ARD` prior), `λ` is a factor common to all of them, equal to 1 for the solution.

*Inputs*

- `prob` - `InverseProblem`: inverse problem (dense or block-diagonal operator)
- `sol` - `InverseSolution`: solution of the problem (except with #link(<api-Gibbs>)[`Gibbs`])
- `rules` - `Tuple` or `Vector` of `ParameterChoice`, or a single rule (`Heuristic` and `LambdaMax` have no criterion)
- `prior` - `RegularizationTerm`: term whose operator `L` is used without solution
- `R` - noise covariance, the same as in #link(<api-solve>)[`solve`]; required by `Discrepancy` and `UPRE`
- `sample` - `Nothing` or `Integer`: sample (frequency) of a block-diagonal problem — required if the solution was computed frequency by frequency; by default, a parameter common to all the samples
- `npoints` - `Integer`: number of points of the grid
- `λrange` - `Nothing` or `Tuple`: bounds of the grid, by default from two decades below the square of the smallest nonzero (generalized) singular value to that of the largest one, extended to one decade around the selected parameters

*Outputs*

- `pa` - #link(<api-ParameterAnalysis>)[`ParameterAnalysis`]

*Example*

```julia
#| eval: false
pa = parameter_analysis(prob; rules = (LCurve(), Discrepancy()), R = σ² * I)
[(r.name, r.λ) for r in pa.rules]
sol = solve(prob, Additive(Lq(1.0); λ = GCV()))
pa = parameter_analysis(prob, sol; rules = GCV())     # criterion at the last iteration
```

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `ParameterAnalysis` <api-ParameterAnalysis>

#el("span", class: "se-api-kind se-api-kind-type")[Type]
]

```julia
#| eval: false
ParameterAnalysis
```

Result of #link(<api-parameter_analysis>)[`parameter_analysis`].

*Fields*

- `λ` - `Vector{Float64}`: grid of regularization parameters, in increasing order
- `misfit` - `Vector{Float64}`: `‖y - Hu‖²_{R⁻¹}` on the grid
- `seminorm` - `Vector{Float64}`: `‖W^{1/2} L u‖²` on the grid
- `rules` - `Vector{RuleAnalysis}`: criterion and selected parameter of each rule
- `solution` - `Nothing` or `NamedTuple`: `λ`, `misfit` and `seminorm` of the solution given to the analysis

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `RuleAnalysis` <api-RuleAnalysis>

#el("span", class: "se-api-kind se-api-kind-type")[Type]
]

```julia
#| eval: false
RuleAnalysis
```

Criterion of a parameter choice rule as a function of `λ` (field `rules` of a #link(<api-ParameterAnalysis>)[`ParameterAnalysis`]).

*Fields*

- `rule` - `ParameterChoice`: rule
- `name` - `String`: name of the rule and of its options
- `quantity` - `String`: quantity represented by `values`
- `values` - `Vector{Float64}`: criterion on the grid of the analysis
- `target` - `Nothing` or `Float64`: level to be reached (`Discrepancy`, `SCurve`)
- `λ` - `Float64`: selected parameter
- `found` - `Bool`: does the rule have a solution?
- `bound` - `Bool`: is the selected parameter a bound of the search interval of #link(<api-solve>)[`solve`], between the squares of the extreme (generalized) singular values? The optimum of the criterion may then lie outside the interval
- `misfit`, `seminorm` - `Float64`: `‖y - Hu‖²` and `‖W^{1/2} L u‖²` for the selected parameter

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `filter_analysis` <api-filter_analysis>

#el("span", class: "se-api-kind se-api-kind-function")[Function]
]

```julia
#| eval: false
filter_analysis(prob, sol; R = nothing, sample = nothing)
```

Filter factors of a solution: part of each (generalized) singular component of the data kept by the regularization. The solution of any algorithm except #link(<api-Gibbs>)[`Gibbs`] is that of the weighted problem `min ‖y - Hu‖² + ‖D^{1/2} L u‖²`, `D` being the scaled weights of the last iteration: the filter factors are defined for all the formulations and priors. For non-quadratic terms, they depend on the solution, i.e. on the data. See #link(<api-filterplot>)[`filterplot`].

*Inputs*

- `prob` - `InverseProblem`: inverse problem (dense or block-diagonal operator)
- `sol` - `InverseSolution`: solution of the problem (except with #link(<api-Gibbs>)[`Gibbs`])
- `R` - noise covariance, the same as in #link(<api-solve>)[`solve`]
- `sample` - `Nothing` or `Integer`: sample (frequency) of a solution computed frequency by frequency

*Outputs*

- `fa` - #link(<api-FilterAnalysis>)[`FilterAnalysis`]

*Example*

```julia
#| eval: false
sol = solve(prob, Multiplicative(Lq(1.0)))
filter_analysis(prob, sol).effective     # effective number of parameters
```

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `FilterAnalysis` <api-FilterAnalysis>

#el("span", class: "se-api-kind se-api-kind-type")[Type]
]

```julia
#| eval: false
FilterAnalysis
```

Result of #link(<api-filter_analysis>)[`filter_analysis`].

*Fields*

- `γ` - `Vector{Float64}`: generalized singular values of `(H, D^{1/2} L)`, in decreasing order
- `factors` - `Vector{Float64}`: filter factors `fᵢ = γᵢ² / (γᵢ² + 1)`, between 0 (component filtered out) and 1 (component kept)
- `nfree` - `Int`: number of components left unregularized (null space of `L`, filter factor 1)
- `effective` - `Float64`: effective number of parameters `nfree + Σᵢ fᵢ`, the trace of the influence matrix `y ↦ H u`
- `ndata`, `nunknowns` - `Int`: numbers of data and of unknowns

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `prior_analysis` <api-prior_analysis>

#el("span", class: "se-api-kind se-api-kind-function")[Function]
]

```julia
#| eval: false
prior_analysis(sol; sample = nothing)
```

Prior distribution of the components `v` of `L u` at the solution: parameters of the generalized Gaussian law of each group, `p(v) ∝ exp(-φ τs |v|^q)` (`φ = 1/q` for real data, 1 for complex data), and standard deviations of the equivalent Gaussian law of each component, defined by the weights of the last iteration. For the additive and multiplicative formulations, the precisions are those of the equivalent Bayesian model (`sol.hyper`). See #link(<api-priorplot>)[`priorplot`].

A component with a small equivalent standard deviation is strongly attracted to zero; a sparse prior gives a large one to the few components that carry the source.

*Inputs*

- `sol` - `InverseSolution`: solution of any algorithm except #link(<api-Gibbs>)[`Gibbs`]
- `sample` - `Nothing` or `Integer`: sample (column of `u`), required if there are several ones

*Outputs*

- `pa` - #link(<api-PriorAnalysis>)[`PriorAnalysis`]

*Example*

```julia
#| eval: false
pa = prior_analysis(solve(prob, Bayesian(Lq(1.0))))
pa.std[argmax(abs.(pa.v))]     # prior standard deviation of the largest component
```

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `PriorAnalysis` <api-PriorAnalysis>

#el("span", class: "se-api-kind se-api-kind-type")[Type]
]

```julia
#| eval: false
PriorAnalysis
```

Result of #link(<api-prior_analysis>)[`prior_analysis`].

*Fields*

- `v` - `Vector`: components of `L u`
- `std` - `Vector{Float64}`: standard deviations of the equivalent Gaussian prior of each component, `1/√(τn Dᵢ)`
- `rows` - `Vector{Vector{Int}}`: components of each group
- `τs`, `q` - `Vector{Float64}`: signal precision and shape of the generalized Gaussian prior of each group (`NaN` for the `ARD` prior and for the mixed norms `Lpq`, which have no density common to the components of the group)
- `smoothed` - `Bool`: `true` if the prior has a smoothing operator, `false` if `L = I` (`v = u`)

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `prior_precision` <api-prior_precision>

#el("span", class: "se-api-kind se-api-kind-function")[Function]
]

```julia
#| eval: false
prior_precision(sol; sample = nothing)
```

Precision (inverse covariance) `τn Lᴴ D L` of the equivalent Gaussian prior of the unknown at the solution, `D` being the weights of the last iteration (#link(<api-SolverWeights>)[`SolverWeights`]). It is the contribution of the prior to the posterior precision `τn (Hᴴ H + Lᴴ D L)`, with the conventions of all the formulations and priors, for real and complex data.

The precision is returned rather than the covariance, which does not exist if `L` is not invertible (e.g. a derivative): the prior is then improper. The weights depend on the solution: this Gaussian law is the local equivalent of the prior, not a law with the covariance of the prior of the formulation. A sparse prior gives a very small variance to the components close to zero.

*Inputs*

- `sol` - `InverseSolution`: solution of any algorithm except #link(<api-Gibbs>)[`Gibbs`]
- `sample` - `Nothing` or `Integer`: sample (column of `u`), required if there are several ones; omitted for an assembled problem (operator along the samples), whose precision is that of `vec(u)`

*Outputs*

- `Q` - `Diagonal` (`L = I`) or `Hermitian` sparse matrix: prior precision

*Example*

```julia
#| eval: false
sol = solve(prob, Bayesian(Lq(1.0)))
Q = prior_precision(sol)
P = inv(Matrix(Q))      # prior covariance, if L is invertible
```

]

= Performance indicators

Trueness, precision and accuracy of a reconstruction with respect to a reference field.

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `relative_error` <api-relative_error>

#el("span", class: "se-api-kind se-api-kind-function")[Function]
]

```julia
#| eval: false
relative_error(uref, u; p = 1)
```

Relative error (trueness, in the sense of ISO 5725) of the reconstruction `u` with respect to the reference `uref`, in percent:

```
RE = 100 ‖uref - u‖_p / ‖uref‖_p
```

The norm is taken over all the entries (all the samples for a space–frequency or space–time unknown). Apply it to a column or a row to get a local indicator, e.g. `relative_error(uref[:, k], u[:, k])` at the `k`-th frequency.

*Inputs*

- `uref` - `AbstractArray`: reference field
- `u` - `AbstractArray` or `InverseSolution`: reconstructed field, with the layout of `uref`
- `p` - `Real`: order of the norm (`1` by default, less sensitive to a few large errors than `2`)

*Outputs*

- `RE` - `Real`: relative error, in %

*Example*

```julia
#| eval: false
relative_error(uref, sol)          # ℓ1 relative error, in %
relative_error(uref, sol.u; p = 2) # ℓ2 relative error
```

*References*

- ISO. Accuracy (trueness and precision) of measurement methods and results – Part 1: General principles and definitions. ISO 5725-1:1994, International Organization for Standardization, 1994.

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `correlation` <api-correlation>

#el("span", class: "se-api-kind se-api-kind-function")[Function]
]

```julia
#| eval: false
correlation(uref, u)
```

Correlation (cosine similarity of shape) between the reconstruction `u` and the reference `uref`, in percent:

```
C = 100 |⟨uref, u⟩| / (‖uref‖₂ ‖u‖₂)
```

It equals 100 % when `u` is proportional to `uref`, whatever the scale factor, and is insensitive to a global phase for complex fields.

*Inputs*

- `uref` - `AbstractArray`: reference field
- `u` - `AbstractArray` or `InverseSolution`: reconstructed field, with the layout of `uref`

*Outputs*

- `C` - `Real`: correlation, in % (`0 ≤ C ≤ 100`)

*Example*

```julia
#| eval: false
correlation(uref, sol) # 100 % for a field proportional to the reference
```

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `precision_metric` <api-precision_metric>

#el("span", class: "se-api-kind se-api-kind-function")[Function]
]

```julia
#| eval: false
precision_metric(sol)
precision_metric(Τ)
precision_metric(Σ; covariance = true)
```

Precision of the estimate, in the sense of ISO 5725 (spread of the estimate, not to be confused with the precision matrix `Τ`): root mean posterior variance of the `n` unknowns,

```
P = √( tr(Σ) / n ),  Σ = Τ⁻¹,
```

i.e. the quadratic mean of the posterior standard deviations. It has the unit of the unknown; the smaller, the more precise. It does not depend on the layout of the unknown: for a space–frequency or space–time problem, the mean runs over all the entries of `u` (all points, all samples), and the correlations between unknowns are not used.

The matrices are real (real data) or complex Hermitian (complex data); in both cases the variances are real. The variances `diag(Τ⁻¹)` are computed from a Cholesky factorization of `Τ` (dense, or sparse for a `SparseMatrixCSC`), without forming `Τ⁻¹`.

*Inputs*

- `sol` - `InverseSolution`: solution obtained with `solve(...; precision = true)` (variances by block solves, see #link(<api-posterior_std>)[`posterior_std`])
- `Τ` - posterior precision matrix of `vec(u)` (`AbstractMatrix`, real symmetric or complex Hermitian positive definite: dense, `Hermitian`/`Symmetric`, `SparseMatrixCSC` or `Diagonal`), or vector of precision blocks, one per sample when the samples are independent (e.g. `sol.precision`)
- `Σ` - same, for a posterior covariance, real or complex (e.g. #link(<api-posterior_covariance>)[`posterior_covariance`], Kalman filter covariances `P_k`)
- `covariance` - `Bool`: `true` if the matrices are covariances, `false` (default) if they are precisions

*Outputs*

- `P` - `Real`: precision indicator, in the unit of the unknown

*Example*

```julia
#| eval: false
sol = solve(prob, Bayesian(Lq(1.0)); R = σ² * I, precision = true)
precision_metric(sol)           # RMS posterior standard deviation
precision_metric(sol.precision) # same, from the precision matrix
```

*References*

- ISO. Accuracy (trueness and precision) of measurement methods and results – Part 1: General principles and definitions. ISO 5725-1:1994, International Organization for Standardization, 1994.

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `accuracy_metric` <api-accuracy_metric>

#el("span", class: "se-api-kind se-api-kind-function")[Function]
]

```julia
#| eval: false
accuracy_metric(uref, sol)
accuracy_metric(uref, u, Τ)
accuracy_metric(uref, u, Σ; covariance = true)
```

Accuracy of the estimate, in the sense of ISO 5725 (trueness and precision combined): root mean squared error, per unknown, of the posterior distribution `N(u, Σ)` with respect to the reference,

```
A = √( (‖uref - u‖₂² + tr(Σ)) / n ),  Σ = Τ⁻¹,
```

where `n = length(u)`: `‖uref - u‖₂² + tr(Σ)` is the expectation of `‖uref - x‖₂²` for `x ~ N(u, Σ)` (squared bias plus variance). Without uncertainty (`Σ = 0`) it reduces to the RMS error of `u`, and `A² = RMS(uref - u)² + P²` with `P` the #link(<api-precision_metric>)[`precision_metric`]. It has the unit of the unknown; the smaller, the more accurate. As for `precision_metric`, the mean runs over all the entries of `u`, whatever its layout.

*Inputs*

- `uref` - `AbstractArray`: reference field (vector, or `nu × ns` matrix)
- `sol` - `InverseSolution`: solution obtained with `solve(...; precision = true)`
- `u` - `AbstractArray`: reconstructed field, with the layout of `uref`
- `Τ` / `Σ` - posterior precision (default) or covariance (`covariance = true`) of `vec(u)`, real or complex: one `n × n` matrix, or a vector of blocks, one per sample; see #link(<api-precision_metric>)[`precision_metric`]
- `covariance` - `Bool`: `true` if the matrices are covariances, `false` (default) if they are precisions

*Outputs*

- `A` - `Real`: accuracy indicator, in the unit of the unknown

*Example*

```julia
#| eval: false
sol = solve(prob, Bayesian(Lq(1.0)); R = σ² * I, precision = true)
accuracy_metric(uref, sol) # √(E² + P²): error and spread combined
```

*References*

- ISO. Accuracy (trueness and precision) of measurement methods and results – Part 1: General principles and definitions. ISO 5725-1:1994, International Organization for Standardization, 1994.

]

#el("div", class: "se-api-entry")[
#el("div", class: "se-api-head")[
== `performance_ratio` <api-performance_ratio>

#el("span", class: "se-api-kind se-api-kind-function")[Function]
]

```julia
#| eval: false
performance_ratio(indicators)
```

Overall performance of several methods compared on several indicators: geometric mean, over the indicators, of the ratio between the indicator of each method and the best one,

```
r_m = ( Π_j I_mj / min_m' I_m'j )^(1 / n_ind).
```

The best possible value is `1`, reached by a method that is the best for every indicator. The indicators must all be such that _smaller is better_ (e.g. #link(<api-relative_error>)[`relative_error`], #link(<api-precision_metric>)[`precision_metric`], #link(<api-accuracy_metric>)[`accuracy_metric`], or `100 - correlation`) and strictly positive.

*Inputs*

- `indicators` - `AbstractMatrix{<:Real}`: one row per method, one column per indicator

*Outputs*

- `r` - `Vector{<:Real}`: performance ratio of each method (`≥ 1`)

*Example*

```julia
#| eval: false
I = [relative_error(uref, s) for s in sols] # one column per indicator
J = [accuracy_metric(uref, s) for s in sols]
performance_ratio([I J])
```

]

