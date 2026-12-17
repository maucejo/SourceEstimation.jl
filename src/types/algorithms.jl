# Resolution algorithms -------------------------------------------------------------

"""
    Algorithm

Resolution algorithm, passed as third argument of [`solve`](@ref).
"""
abstract type Algorithm end

"""
    IR()

Iteratively Reweighted algorithm derived from the direct application of the first-order optimality condition (Aucejo & De Smet, JSV 2020; MSSP 2020). Algorithm of the additive and multiplicative formulations.

**Example**
```julia
# same as solve(prob, Multiplicative(Lq(1.0)))
sol = solve(prob, Multiplicative(Lq(1.0)), IR())
sol.iterations, sol.converged
```

**References**
- M. Aucejo, O. De Smet. Multi-parameter multiplicative regularization: an application to force reconstruction problems. *Journal of Sound and Vibration*, 469:115135, 2020. [doi:10.1016/j.jsv.2019.115135](https://doi.org/10.1016/j.jsv.2019.115135)
- M. Aucejo, O. De Smet. A novel algorithm for solving multiplicative mixed-norm regularization problems. *Mechanical Systems and Signal Processing*, 140:106887, 2020. [doi:10.1016/j.ymssp.2020.106887](https://doi.org/10.1016/j.ymssp.2020.106887)
"""
struct IR <: Algorithm end

"""
    MAP()

Maximum a posteriori estimate of the hierarchical Bayesian model — optimal Bayesian regularization (Aucejo & De Smet, MSSP 2019). Default algorithm for [`Bayesian`](@ref) with `Lq` priors.

**Example**
```julia
# same as solve(prob, Bayesian(Lq(1.0)))
sol = solve(prob, Bayesian(Lq(1.0)), MAP())
```

**References**
- M. Aucejo, O. De Smet. An optimal Bayesian regularization for force reconstruction problems. *Mechanical Systems and Signal Processing*, 126:98–115, 2019. [doi:10.1016/j.ymssp.2019.02.021](https://doi.org/10.1016/j.ymssp.2019.02.021)
"""
struct MAP <: Algorithm end

"""
    USampler

Draw of the unknown `u` at each iteration of the [`Gibbs`](@ref) sampler (`Lq` priors): [`ModeApproximation`](@ref) (default, MSSP 2018) or [`ScaleMixture`](@ref) (exact).

**References**
- M. Aucejo, O. De Smet. On a full Bayesian inference for force reconstruction problems. *Mechanical Systems and Signal Processing*, 104:36–59, 2018. [doi:10.1016/j.ymssp.2017.10.023](https://doi.org/10.1016/j.ymssp.2017.10.023)
"""
abstract type USampler end

"""
    ModeApproximation()

Draw of `u` in the [`Gibbs`](@ref) sampler as in Aucejo & De Smet (MSSP 2018, Eqs. (34)–(36)), default: Gaussian approximation of its full conditional at its mode, computed by the IR algorithm, with the precision `τn (Hᴴ H + Lᴴ D L)` of the last IR solve. Any shape, estimated or fixed; approximate for `q ≠ 2`.

**Example**
```julia
alg = Gibbs(u_step = ModeApproximation())          # same as Gibbs()
```

**References**
- M. Aucejo, O. De Smet. On a full Bayesian inference for force reconstruction problems. *Mechanical Systems and Signal Processing*, 104:36–59, 2018. [doi:10.1016/j.ymssp.2017.10.023](https://doi.org/10.1016/j.ymssp.2017.10.023)
"""
struct ModeApproximation <: USampler end

"""
    ScaleMixture()

Exact draw of `u` in the [`Gibbs`](@ref) sampler, by data augmentation. For `0 < q ≤ 2`, the generalized Gaussian prior of each component of `L u` is a Gaussian scale mixture (West, Biometrika 1987; Polson, Scott & Windle, JRSS B 2014): `exp(-φ τs |v|^q) = ∫ exp(-σ |v|²) g(σ) dσ`, `g` being the density of a positive stable variable of index `q/2`, for real and circular complex data alike. At each iteration, after the hyperparameters (shapes included, by HMC, when estimated), one latent precision per component is drawn from its full conditional - exponentially tilted stable, `σᵢ ∝ exp(-σᵢ |vᵢ|²) g(σᵢ)` (Kanter's representation and fast rejection), inverse Gaussian for `q = 1` (Park & Casella, JASA 2008) -, then `u` from its exact Gaussian full conditional, of precision `τn (Hᴴ H + Lᴴ D L)` with `c τn Dᵢ = σᵢ` (`c = 1/2` real, `1` complex). Gaussian groups (`q = 2`) need no latent variable. When both are estimated, the shape and the signal precision of a group are drawn jointly given `u` (HMC on `q` from its full conditional with `τs` integrated out, then `τs | q, u`), and a scale move `u_g → t u_g`, `τs_g → t^(-q) τs_g` (generalized Gibbs step, Liu & Sabatti, Biometrika 2000; slice sampling of `log t`) moves them along the ridge of their posterior. The chain then samples the exact posterior of the hierarchical model, with one linear solve per iteration (no IR loop). The cost of the latent draws grows like `Σᵢ φ τs |vᵢ|^q ≈ kM/q` stable draws per group and iteration.

Requires `0 < q ≤ 2`, and `shape_bounds` within `]0, 2]` for estimated shapes: an `ArgumentError` is thrown otherwise.

**Example**
```julia
alg = Gibbs(u_step = ScaleMixture(), nsamples = 5000, burnin = 1000)
sol = solve(prob, Bayesian(Groups(r1 => Lq(0.5), r2 => Lq(2.0)); q = Fixed()), alg)
sol = solve(prob, Bayesian(Lq(1.0)), alg) # complete formulation: shapes estimated
lo, up = credible_interval(sol)
```

**References**
- M. West. On scale mixtures of normal distributions. *Biometrika*, 74(3):646–648, 1987. [doi:10.1093/biomet/74.3.646](https://doi.org/10.1093/biomet/74.3.646)
- N. G. Polson, J. G. Scott, J. Windle. The Bayesian bridge. *Journal of the Royal Statistical Society: Series B*, 76(4):713–733, 2014. [doi:10.1111/rssb.12042](https://doi.org/10.1111/rssb.12042)
- T. Park, G. Casella. The Bayesian Lasso. *Journal of the American Statistical Association*, 103(482):681–686, 2008. [doi:10.1198/016214508000000337](https://doi.org/10.1198/016214508000000337)
- M. Kanter. Stable densities under change of scale and total variation inequalities. *The Annals of Probability*, 3(4):697–707, 1975. [doi:10.1214/aop/1176996309](https://doi.org/10.1214/aop/1176996309)
- M. Hofert. Efficiently sampling nested Archimedean copulas. *Computational Statistics & Data Analysis*, 55(1):57–70, 2011. [doi:10.1016/j.csda.2010.04.025](https://doi.org/10.1016/j.csda.2010.04.025)
- J. S. Liu, C. Sabatti. Generalised Gibbs sampler and multigrid Monte Carlo for Bayesian computation. *Biometrika*, 87(2):353–369, 2000. [doi:10.1093/biomet/87.2.353](https://doi.org/10.1093/biomet/87.2.353)
"""
struct ScaleMixture <: USampler end

"""
    Gibbs(; nsamples = 5000, burnin = 2000, thin = 1, nchains = 4, leapfrog = 10, u_step = ModeApproximation(), rng = Random.default_rng())

Full Bayesian inference of the hierarchical model of [`Bayesian`](@ref) (Aucejo & De Smet, MSSP 2018). With `Lq` priors (possibly in `Groups`): hybrid Gibbs sampler drawing, at each iteration and for each group, the shape parameter `q_g` (constrained Hamiltonian Monte Carlo), the signal precision `τs_g` and the noise precision `τn` (Gamma full conditionals), then the unknown `u`: by default (`u_step = ModeApproximation()`, as in the paper) from the Gaussian approximation of its full conditional at its mode (IR algorithm), approximate for `q ≠ 2`; with `u_step = ScaleMixture()`, exactly, by a Gaussian scale mixture representation of the prior (`0 < q ≤ 2`; the shape and the signal precision of a group are then drawn jointly). Hyperparameters fixed in the formulation are not sampled: `q = Fixed()` gives the extended formulation of the paper, fixed `τn` and `τs` the standard one.

Several chains (`nchains`, 4 by default) run in parallel (tasks on the Julia threads): the first one starts from `init` (or the default starting point), the others from over-dispersed perturbations of it, or each from its own element of a vector `init`. Their agreement is measured by the rank-normalized split R̂ of each sampled hyperparameter (Vehtari et al. 2021): `sol.converged` requires `R̂ < 1.01` (with a single chain, a Geweke z-score `|z| < 2`), and `solve` warns when a test fails or when an effective sample size is below 100. Chains that depend on their starting point, which a single chain cannot reveal, are thus detected.

The pooled chains are returned in `sol.posterior`, used by [`posterior_std`](@ref), [`posterior_covariance`](@ref), [`posterior_samples`](@ref) and [`credible_interval`](@ref); `sol.u` is the posterior median. With an [`ARD`](@ref) prior, the element-wise precisions are drawn from their Gamma full conditionals and `u` from its exact Gaussian full conditional: the sampler is then exact.

!!! warning "Estimated shapes"
    With estimated shapes (complete formulation), the Gaussian approximation of the full conditional of `u` can drive the shapes towards their lower bound on ill-posed problems: the components of the mode close to zero get almost zero variances, so that the draws of `u` favour small shapes at the next update of `q`, and so on. Check the chains of `q` (`sol.posterior.q`), or keep the shapes fixed (`Bayesian(prior; q = Fixed())`, extended formulation), or use the exact sampler `ScaleMixture()`, which removes this artefact.

**Inputs**
- `nsamples` - `Integer`: number of draws kept after the burn-in (and thinning)
- `burnin` - `Integer`: number of iterations discarded at the beginning of the chain (the step size of the HMC update is adapted during this period)
- `thin` - `Integer`: one iteration kept every `thin` iterations after the burn-in
- `nchains` - `Integer`: number of chains, run in parallel; `sol.posterior` holds `nchains × nsamples` draws
- `leapfrog` - `Integer`: number of leapfrog steps of the HMC update of the shape parameters
- `u_step` - `USampler`: draw of `u` for `Lq` priors, [`ModeApproximation`](@ref) (default, MSSP 2018) or [`ScaleMixture`](@ref) (exact, `0 < q ≤ 2`); not used with an `ARD` prior, whose sampler is always exact
- `rng` - `AbstractRNG`: random number generator, from which one independent generator per chain (and per frequency for frequency-by-frequency resolutions) is seeded

**Outputs**
- `alg` - `Gibbs`: algorithm, to be passed to [`solve`](@ref)

**Example**
```julia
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

**References**
- M. Aucejo, O. De Smet. On a full Bayesian inference for force reconstruction problems. *Mechanical Systems and Signal Processing*, 104:36–59, 2018. [doi:10.1016/j.ymssp.2017.10.023](https://doi.org/10.1016/j.ymssp.2017.10.023)
- R. M. Neal. MCMC using Hamiltonian dynamics. In *Handbook of Markov Chain Monte Carlo*, pp. 113–162. Chapman and Hall/CRC, 2011.
- J. Geweke. Evaluating the accuracy of sampling-based approaches to the calculation of posterior moments. In *Bayesian Statistics 4*, pp. 169–193. Oxford University Press, 1992.
- A. Gelman, D. B. Rubin. Inference from iterative simulation using multiple sequences. *Statistical Science*, 7(4):457–472, 1992. [doi:10.1214/ss/1177011136](https://doi.org/10.1214/ss/1177011136)
- A. Vehtari, A. Gelman, D. Simpson, B. Carpenter, P.-C. Bürkner. Rank-normalization, folding, and localization: an improved R̂ for assessing convergence of MCMC. *Bayesian Analysis*, 16(2):667–718, 2021. [doi:10.1214/20-BA1221](https://doi.org/10.1214/20-BA1221)
- M. West. On scale mixtures of normal distributions. *Biometrika*, 74(3):646–648, 1987. [doi:10.1093/biomet/74.3.646](https://doi.org/10.1093/biomet/74.3.646)
- N. G. Polson, J. G. Scott, J. Windle. The Bayesian bridge. *Journal of the Royal Statistical Society: Series B*, 76(4):713–733, 2014. [doi:10.1111/rssb.12042](https://doi.org/10.1111/rssb.12042)
"""
struct Gibbs{R<:AbstractRNG, U<:USampler} <: Algorithm
    nsamples::Int
    burnin::Int
    thin::Int
    nchains::Int
    leapfrog::Int
    u_step::U
    rng::R
    function Gibbs(; nsamples::Integer = 5000, burnin::Integer = 2000, thin::Integer = 1,
                   nchains::Integer = 4, leapfrog::Integer = 10, u_step::USampler = ModeApproximation(),
                   rng::AbstractRNG = Random.default_rng())
        nsamples >= 2 || throw(ArgumentError("nsamples must be ≥ 2"))
        burnin >= 0 || throw(ArgumentError("burnin must be ≥ 0"))
        thin >= 1 || throw(ArgumentError("thin must be ≥ 1"))
        nchains >= 1 || throw(ArgumentError("nchains must be ≥ 1"))
        leapfrog >= 1 || throw(ArgumentError("leapfrog must be ≥ 1"))
        return new{typeof(rng), typeof(u_step)}(nsamples, burnin, thin, nchains, leapfrog, u_step, rng)
    end
end

# Same settings, other random number generator
with_rng(alg::Gibbs, rng) = Gibbs(; alg.nsamples, alg.burnin, alg.thin, alg.nchains, alg.leapfrog, alg.u_step, rng)

"""
    ElementWise()

Element-wise Bayesian algorithm (Relevance Vector Regression), internal: the algorithm of [`Bayesian`](@ref) with an [`ARD`](@ref) prior, selected by [`default_algorithm`](@ref). Each component of `L u` has its own Gaussian prior precision, estimated jointly with `u` (sparse Bayesian learning).
"""
struct ElementWise <: Algorithm end

"""
    default_algorithm(formulation)

Algorithm used by `solve(prob, formulation)` when none is given.

**Inputs**
- `formulation` - `Formulation`: `Additive`, `Multiplicative` or `Bayesian`

**Outputs**
- `alg` - `Algorithm`: `IR()` for the additive and multiplicative formulations, `MAP()` for the Bayesian formulation with `Lq` priors, the element-wise algorithm (Relevance Vector Regression) with an `ARD` prior
"""
default_algorithm(::Additive) = IR()
default_algorithm(::Multiplicative) = IR()
default_algorithm(::Bayesian) = MAP()
default_algorithm(::Bayesian{<:ARDPrior}) = ElementWise()
