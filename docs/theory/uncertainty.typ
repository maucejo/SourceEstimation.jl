#import "/.calepin/calepin.typ" as calepin
#import "/_lib/ui.typ": *
#show: math-html

#set document(title: [Posterior uncertainty])
#metadata((description: "Gaussian approximation of the posterior, marginal covariances by block solves and sampling by perturbation-optimization.")) <website-metadata>

#set math.equation(numbering: n => numbering("(1)", n), supplement: "Eq.")

#title()

This page explains how `SourceEstimation.jl` quantifies the uncertainty of a reconstruction (`solve(...; precision = true)`), and why it works with the posterior *precision* rather than the covariance.

= Gaussian approximation

The posterior distribution of the sources is not Gaussian in general, because the $ell_q$ prior with $q < 2$ is not. At the fixed point of the IR algorithm, however, each penalty $norm(bold(v)_g)_(q_g)^(q_g)$ is replaced by the quadratic form $bold(v)_g^sf(H) bold(W)_g bold(v)_g$ of the last linear solve, i.e. the prior by a Gaussian distribution. With a Gaussian likelihood, the posterior is then Gaussian:

$ p(bold(u) | bold(y)) approx cal(N)(bold(u) | hat(bold(u)), bold(Sigma)), $

where the posterior mean $hat(bold(u))$, i.e. the solution of the IR algorithm, and the posterior covariance $bold(Sigma)$ are given by

$ hat(bold(u)) = tau_n bold(Sigma) bold(H)^sf(H) bold(y), quad bold(Sigma) = tau_n^(-1) bold(A)^(-1), quad bold(A) = bold(H)^sf(H) bold(H) + bold(L)^sf(H) bold(D) bold(L). $

The distribution is a real normal distribution for real data, a circular complex normal distribution for complex data. $bold(H)$ is the whitened operator ($bold(M)^sf(H)$ being the transpose or the conjugate transpose, so that $bold(A)$ is symmetric or Hermitian positive definite) and $tau_n$ is the noise precision. The matrix $bold(D) = "diag"(lambda_1 bold(W)_1, dots, lambda_G bold(W)_G)$ contains the IR weights $bold(W)_g$ of the last linear solve, scaled by the effective regularization parameter $lambda_g$ of each group (see the #link("algorithms.html#fixed-point")[fixed point of the IR algorithm]):

#table(
  columns: (auto, auto, auto),
  align: left,
  table.header([*Formulation*], [*$lambda_g$*], [*$tau_n$*]),
  [Additive],
  [$lambda_g$ (fixed or chosen by a rule)],
  [$1$ with $bold(R)$, estimated otherwise (#link(<noise-precision>)[below])],

  [Multiplicative],
  [$alpha$ (OMR) or $alpha_g$ (MPMR)],
  [$1$ with $bold(R)$, estimated otherwise (#link(<noise-precision>)[below])],

  [Bayesian MAP, real data], [$2 tau_(s,g) slash (q_g tau_n)$], [estimated or fixed],
  [Bayesian MAP, complex data], [$tau_(s,g) slash tau_n$], [estimated or fixed],
  [Bayesian ARD],
  [no IR weights: $bold(D) = bold(tau) slash tau_n$ (element-wise prior precisions)],
  [estimated or fixed],
)

The approximation is exact for quadratic priors ($q = 2$) with fixed hyperparameters. Otherwise, it describes the posterior around its mode only.

The solver works with the inverse of the covariance, that is the posterior *precision* matrix:

$ bold(Tau) = bold(Sigma)^(-1) = tau_n space.hair bold(A), $ <eq-precision>

which is the matrix of the last linear solve up to the factor $tau_n$.

= Hyperparameters for a known regularization parameter <noise-precision>

The additive and multiplicative formulations give $hat(bold(u))$ and $bold(D)$, but not the noise and signal precisions. These are recovered from the #link("bayesian.html#hierarchical-model")[hierarchical Bayesian model]. With fixed hyperparameters, its MAP estimate is the problem solved by the IR algorithm, $norm(bold(r))^2 + sum_g lambda_g norm(bold(v)_g)_(q_g)^(q_g)$ with $bold(r) = bold(y) - bold(H u)$ and $bold(v)_g = bold(L)_g bold(u)_g$. For a mixed norm `Lpq`, $q_g$ is the outer exponent $q$. The model differs between real and complex data. With $c = 1 slash 2$ and $phi_g = 1 slash q_g$ for real data, and $c = phi_g = 1$ for complex data, the likelihood is proportional to $exp(-c tau_n norm(bold(r))^2)$, the prior of group $g$ to $exp(-phi_g tau_(s,g) norm(bold(v)_g)_(q_g)^(q_g))$, and:

$ lambda_g = (phi_g tau_(s,g)) / (c tau_n). $

*Noise precision.* When $bold(R)$ is given, it is taken as the exact noise covariance of the data, so that the whitened noise has unit variance and $tau_n = 1$. When $bold(R)$ is not known, the hyperparameters are estimated from the data, with the weights $bold(W)_g$ of the last linear solve held fixed. In the Gaussian approximation, the prior of group $g$ is proportional to $exp(-c tau_(u,g) bold(v)_g^sf(H) bold(W)_g bold(v)_g)$, where $tau_(u,g)$ is the precision of the approximated prior, and the IR problem is its MAP estimate for $lambda_g = tau_(u,g) slash tau_n$. With $p(tau) prop 1 slash tau$ for each precision, i.e. a flat prior on its logarithm, Bayes' rule gives, for the density of $(log tau_n, log bold(tau)_u)$,

$ p(log tau_n, log bold(tau)_u | bold(y)) prop p(bold(y) | tau_n, bold(tau)_u) = integral_bold(u) p(bold(y) | bold(u), tau_n) space.hair p(bold(u) | bold(tau)_u) space.hair d bold(u). $

All the distributions being normal (real or circular complex), the data follow a normal distribution of zero mean and covariance $bold(H) (bold(L)^sf(H) bold(D)_u bold(L))^(-1) bold(H)^sf(H) + tau_n^(-1) bold(I)$, with $bold(D)_u = "diag"(tau_(u,1) bold(W)_1, dots, tau_(u,G) bold(W)_G)$. The regularization parameters being known, $bold(D)_u = tau_n bold(D)$, so that this covariance is $tau_n^(-1) bold(Sigma)_y$ with $bold(Sigma)_y = bold(I) + bold(H) (bold(L)^sf(H) bold(D) bold(L))^(-1) bold(H)^sf(H)$, and the MAP estimate of $(tau_n, bold(tau)_u)$ reduces to the maximization over $tau_n$ of:

$ log p(log tau_n | bold(y)) = nu log tau_n - c tau_n Q_y + "const", quad Q_y = bold(y)^sf(H) bold(Sigma)_y^(-1) bold(y) = bold(y)^sf(H) (bold(y) - bold(H) hat(bold(u))), $

with $nu = N slash 2$ for $N$ real data and $nu = N$ for $N$ complex data, the determinant of $bold(Sigma)_y$ not depending on $tau_n$. The second form of $Q_y$ follows from the push-through identity: it costs a single product by $bold(H)$, and it holds even when $bold(D)$ or $bold(L)$ is singular. The first-order optimality condition gives

$ hat(tau)_n = nu / (c Q_y) = N / Q_y, quad hat(tau)_(u,g) = lambda_g hat(tau)_n. $

The factors $nu$ and $c$ differ between real and complex data, but their ratio is the same: $hat(tau)_n = N slash Q_y$ in both cases, $N$ counting real or complex data. The Bayesian formulation uses the same #link("bayesian.html#hyperpriors")[hyperpriors] and gives the same value for $b -> 0$.

*Signal precisions.* The precision $tau_(u,g)$ of the approximated prior is not the precision $tau_(s,g)$ of the generalized Gaussian prior of the Bayesian formulation. Both give the same MAP estimate, $lambda_g = tau_(u,g) slash tau_n = phi_g tau_(s,g) slash (c tau_n)$, hence $hat(tau)_(s,g) = c hat(tau)_(u,g) slash phi_g$:

#table(
  columns: (auto, 1fr, 1fr),
  align: left,
  table.header([], [*Real data*], [*Complex data*]),
  [$lambda_g$], [$tau_(u,g) slash tau_n = 2 tau_(s,g) slash (q_g tau_n)$], [$tau_(u,g) slash tau_n = tau_(s,g) slash tau_n$],
  [$log p(tau_n | bold(y))$], [$N/2 log tau_n - tau_n Q_y slash 2$], [$N log tau_n - tau_n Q_y$],
  [Noise precision $hat(tau)_n$], [$N slash Q_y$], [$N slash Q_y$],
  [Precision of the approximated prior $hat(tau)_(u,g)$], [$lambda_g hat(tau)_n$], [$lambda_g hat(tau)_n$],
  [Signal precision $hat(tau)_(s,g)$], [$q_g lambda_g hat(tau)_n slash 2$], [$lambda_g hat(tau)_n$],
)

The signal precisions differ between real and complex data unless $q_g = 2$, where $hat(tau)_(s,g) = hat(tau)_(u,g) = lambda_g hat(tau)_n$ for both fields. In terms of $tau_(u,g)$, the posterior precision reads $bold(Tau) = tau_n bold(H)^sf(H) bold(H) + bold(L)^sf(H) bold(D)_u bold(L)$. Only $tau_(s,g)$ is returned, for consistency with the Bayesian formulation. $hat(tau)_(u,g) = lambda_g hat(tau)_n$ is obtained from `sol.λ` and `sol.hyper.τn`, or in general as $c hat(tau)_(s,g) slash phi_g$.

When the frequencies are solved one by one, the hyperparameters are estimated for each frequency. They are returned in `sol.hyper.τn` and `sol.hyper.τs` (one value per group).

= Precision rather than covariance

`sol.precision` returns $bold(Tau)$, not $bold(Sigma)$:

- $bold(Tau)$ is the matrix *already built* by the solver, so it comes at no extra cost;
- It is sparse for assembled space–frequency problems (blocks plus a band), whereas the covariance $bold(Sigma)$ is dense: a few megabytes for $bold(Tau)$ against 1.3 GB for $bold(Sigma)$ for 21 points and 451 frequencies;
- It contains all the information on the posterior, including the correlations between samples (frequencies or time steps).

`sol.posterior` stores a factorization of $bold(A)$ chosen by dispatch, as for the resolution: dense Cholesky (normal equations), Woodbury factorization (underdetermined regime, factorization of $bold(I) + bold(H) bold(D)^(-1) bold(H)^sf(H)$ of size $n_y$), sparse Cholesky (CHOLMOD) or one factorization per block. All the posterior quantities are computed on demand from this factorization, by applying $bold(A)^(-1)$ to blocks of right-hand sides. $bold(Sigma)$ is never formed by default.

= Marginal covariances by block solves

The unknowns are ordered sample by sample (frequency or time step), $bold(u) = [bold(u)_1; dots; bold(u)_(n_s)]$, with $n = n_u n_s$. Let $bold(E)_j = bold(e)_j times.o bold(I)_(n_u)$ be the $n times n_u$ matrix that selects sample $j$, so that $bold(u)_j = bold(E)_j^sf(T) bold(u)$. The diagonal block of sample $j$ is then:

$ bold(Sigma)_(j j) = bold(E)_j^sf(T) bold(Tau)^(-1) bold(E)_j = 1/tau_n bold(E)_j^sf(T) bold(X)_j, quad bold(X)_j = bold(A)^(-1) bold(E)_j. $

The block solve $bold(A) bold(X)_j = bold(E)_j$ has $n_u$ right-hand sides and gives the $n_u$ columns of the covariance associated with sample $j$. $bold(E)_j^sf(T)$ only keeps the $n_u$ rows of the same sample.

The exact marginal covariances are thus obtained without forming the $n times n$ covariance matrix (memory $n dot n_u$ during the computation, $n_s n_u^2$ for the result). `posterior_std` takes the square root of their diagonal, `posterior_covariance(sol; full = true)` returns the full covariance.

This computation applies to every problem, but it only matters when $bold(A)$ couples the samples. For a single-frequency problem, $n_s = 1$ and $bold(Sigma) = bold(A)^(-1) slash tau_n$. When $bold(A)$ is block diagonal, each block is factorized and inverted separately, $bold(Sigma)_(j j) = bold(A)_j^(-1) slash tau_n$. This is the case for space–frequency problems with independent frequencies (`Lq` and `ARD` priors), and also with a mixed norm `Lpq` without operator `Lc`. Such a norm couples the frequencies only through the weights $bold(W)$, which are fixed at the fixed point. The samples are actually coupled in two cases: space–time problems, where $bold(H)$ couples the time steps, and assembled problems with an operator `Lc` along the samples. There $bold(Sigma)_(j j)$ differs from $bold(A)_j^(-1) slash tau_n$, and the block solves with the global factorization (dense, or sparse with CHOLMOD) avoid forming the $n times n$ covariance.

= Posterior sampling

A sample $bold(u)^((k))$ of the posterior distribution is drawn as

$ bold(u)^((k)) = hat(bold(u)) + bold(S) space.hair bold(z)^((k)), quad bold(S) bold(S)^sf(H) = bold(Sigma), $ <eq-sampling>

where $bold(z)^((k))$ is a vector of independent standard normal variables (circular complex for complex data). Then $"Cov"(bold(S) bold(z)^((k))) = bold(S) bold(S)^sf(H) = bold(Sigma)$, so any square root $bold(S)$ of the covariance is suitable, square or rectangular. Computing the usual one, the Cholesky factor of $bold(Sigma)$, requires $bold(Sigma)$ itself, which the package avoids. It uses one of two square roots built from the factorization of $bold(A)$ that the solver already has.

== Cholesky factor of the precision

When the solver has a Cholesky factorization $bold(A) = bold(C)^sf(H) bold(C)$, with $bold(C)$ upper triangular (normal equations, CHOLMOD), then $bold(Sigma) = tau_n^(-1) bold(C)^(-1) bold(C)^(-sf(H))$ and:

$ bold(S) = 1/sqrt(tau_n) bold(C)^(-1). $

Each sample costs one triangular solve $bold(C) space.hair bold(x) = bold(z)^((k))$, with $bold(z)^((k))$ of size $n$.

== Perturbation–optimization

In the underdetermined regime, the solver has no Cholesky factor of $bold(A)$ ($n times n$) but a factorization of $bold(I) + bold(H) bold(D)^(-1) bold(H)^sf(H)$ ($n_y times n_y$). The square root is then taken from the rectangular matrix, known without any computation, namely:

$ bold(B) = mat(bold(H); bold(D)^(1 slash 2) bold(L)), quad bold(B)^sf(H) bold(B) = bold(A), $

namely $bold(S) = tau_n^(-1 slash 2) bold(A)^(-1) bold(B)^sf(H)$, for which $bold(S) bold(S)^sf(H) = tau_n^(-1) bold(A)^(-1) bold(A) bold(A)^(-1) = bold(Sigma)$. With $bold(z)^((k)) = (bold(epsilon)_1, bold(epsilon)_2)$ of size $n_y + p$, $p$ being the number of rows of $bold(L)$, @eq-sampling becomes

$ bold(u)^((k)) = hat(bold(u)) + 1/sqrt(tau_n) bold(A)^(-1) (bold(H)^sf(H) bold(epsilon)_1 + bold(L)^sf(H) bold(D)^(1 slash 2) bold(epsilon)_2), $ <eq-po>

which only requires applying $bold(A)^(-1)$, i.e. a linear solve with the factorization of the solver @Orieux2012 @Papandreou2010. Each sample costs $O(n_y n)$ instead of an $O(n^3)$ factorization. The name comes from the interpretation of @eq-po: $bold(u)^((k))$ is the solution of the weighted Tikhonov problem of the last linear solve, whose data and prior have been perturbed,

$ bold(u)^((k)) = limits("argmin")_bold(x) space.thin norm(bold(y) + bold(epsilon)_1 slash sqrt(tau_n) - bold(H) space.hair bold(x))_2^2 + norm(bold(D)^(1 slash 2) bold(L) space.hair bold(x) - bold(epsilon)_2 slash sqrt(tau_n))_2^2. $

== Same distribution

Both square roots give exactly the same distribution $cal(N)(hat(bold(u)), bold(Sigma))$. They are even related. Indeed, with the QR factorization $bold(B) = bold(Q)_B bold(C)$, where $bold(C)$ is the Cholesky factor of $bold(A)$,

$ bold(A)^(-1) bold(B)^sf(H) bold(epsilon) = bold(C)^(-1) bold(C)^(-sf(H)) bold(C)^sf(H) bold(Q)_B^sf(H) space.thin bold(epsilon) = bold(C)^(-1) (bold(Q)_B^sf(H) space.thin bold(epsilon)), $

and $bold(Q)_B^sf(H) space.thin bold(epsilon)$ is a standard normal vector of size $n$, since $bold(Q)_B$ has orthonormal columns. Perturbation–optimization is thus the Cholesky sampler, without ever computing $bold(C)$ or $bold(Q)_B$. This justifies its use in the package:

+ *no additional factorization*: the factorization of the solver is enough in every regime;
+ *no covariance*: neither $bold(Sigma)$ nor its square root is formed; for assembled problems, the joint samples keep the correlations between samples (frequencies or time steps) with the sole sparse factorization of $bold(A)$;
+ *a single code* for all the regimes and operators (dense, blocks, sparse).

Variants with approximate optimization corrected by a Metropolis–Hastings step @Gilavert2015, and a unifying review @Vono2022, are available in the literature.

= Credible intervals

`credible_interval(sol; level = 0.95)` computes the empirical quantiles (1 - level)/2 and (1 + level)/2 of posterior samples, component by component (real and imaginary parts separately for complex data).

= Performance indicators

When a reference field is available, the posterior variances also enter the #link("performance.html")[precision and accuracy indicators] (`precision_metric`, `accuracy_metric`), which measure the spread of the posterior and its distance to the reference.

#bibliography("/refs.bib", title: [References], style: "ieee")
