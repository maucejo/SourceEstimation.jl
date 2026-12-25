#import "/.calepin/calepin.typ" as calepin
#import "/_lib/ui.typ": *
#show: math-html

#set document(title: [Algorithms])
#metadata((description: "Iteratively reweighted algorithm, resolution strategies and linear solvers of SourceEstimation.jl.")) <website-metadata>

#set math.equation(numbering: n => numbering("(1)", n), supplement: "Eq.")

#title()

All the formulations of `SourceEstimation.jl` lead to the same computational kernel: a sequence of weighted Tikhonov problems. The data may be real or complex. With the notations of the #link("inverse-problems.html")[first page], where $bold(A)^sf(H)$ is the transpose for real data and the conjugate transpose for complex data, all the formulas below hold in both cases. This page describes the iteratively reweighted algorithm, the resolution strategies of space–frequency and space–time problems, and the linear solvers.

= Iteratively reweighted algorithm

The IR algorithm (`IR()`) is derived from the direct application of the first-order optimality condition of the regularized problem @Aucejo2019c @Aucejo2020b. It is the algorithm of the additive and multiplicative formulations, and the $bold(u)$-step of the Bayesian MAP.

== Fixed point

At iteration $k + 1$, with $bold(v) = bold(L u)^((k))$:

+ compute the local weights $bold(W)$ and the penalties $P_g = s_g R_g (bold(V)_g)$ of the groups ($s_g = 2 slash q_g$ for real data, 1 for complex data);
+ update the regularization parameter(s) — fixed, chosen by a rule, adaptive ($alpha$ or $alpha_g$ of the #link("regularization.html")[multiplicative formulations]) or given by the hyperparameters of the #link("bayesian.html")[Bayesian model];
+ solve the weighted Tikhonov problem:
  $
  (bold(H)^sf(H) + bold(L)^sf(H) bold(D) bold(L)) bold(u) = bold(H)^sf(H) bold(y), quad bold(D) = "diag"(lambda_1 bold(W)_1, dots, lambda_G bold(W)_G),
  $ <eq-ir>
  where $bold(L)$ is the global operator assembled from the operators $bold(L)_g$ of the groups, $bold(W)_g$ are the weights of group $g$ and $lambda_g$ is its regularization parameter:

  #table(
    columns: (auto, auto),
    align: left,
    table.header([*Formulation*], [*$lambda_g$*]),
    [Additive], [$lambda_g$ (fixed or chosen by a rule)],
    [Multiplicative], [$alpha$ (OMR) or $alpha_g$ (MPMR)],
    [Bayesian MAP], [$tau_(s,g) slash tau_n$],
  )

  With a single parameter ($lambda_g = lambda$ for all $g$), $bold(D) = lambda bold(W)$.

The iterations stop when the relative variation $norm(bold(u)^((k+1)) - bold(u)^((k)))_1 slash norm(bold(u)^((k)))_1$ falls below `tol`, or after `maxiter` iterations (100 by default, 200 for the relevance vector regression). In the latter case, `sol.converged` is false and `solve` displays a warning, which gives the number of frequencies concerned for a frequency-by-frequency resolution. The initial solution is a Tikhonov solution whose parameter is given by `init`. By default, it is chosen by `Heuristic()` for the multiplicative formulations and equal to the parameter of the formulation (or selected by its choice rule) for the additive one.

== Weights from the optimality condition

The weights are such that $partial (s R) slash partial v_(i j)^* = W_(i j) v_(i j)$, where $partial slash partial v^*$ is the Wirtinger derivative for complex data and half the ordinary derivative for real data (see the #link("inverse-problems.html")[notations]). This turns the non-quadratic penalty into a sequence of quadratic ones, with real and positive weights:

$ ell_q: W_i = a space.hair max(epsilon, abs(v_i))^(q-2), $
$ ell_(p q): W_(i j) = a space.hair max(epsilon^p, S_i)^(q slash p - 1) dot.c max(epsilon, abs(v_(i j)))^(p - 2), quad S_i = sum_j abs(v_(i j))^p. $

where $a = s q slash 2$, i.e. $a = 1$ for real data and $a = q slash 2$ for complex data. For the mixed norm, the inner exponent $p$ cancels out of this prefactor (see the #link("regularization.html#penalty-scale")[derivation]). The difference between the two fields is thus entirely contained in the weights: $lambda = tau_s slash tau_n$ in both cases, and the precision of the equivalent Gaussian prior of $v_i$ is $tau_n lambda W_i = tau_s W_i$.

The damping $epsilon$ avoids divisions by zero for $q < 2$; it is set once and for all to the 5 % quantile of $abs(bold(L u)^((0)))$, per group. For quadratic terms, $bold(W) = bold(I)$: with the additive formulation, the initial solution is the final one and a single linear solve is performed.

= Resolution strategies

The rows of the unknown are the points and the columns the samples. The strategy is chosen by multiple dispatch on the operator and on the coupling induced by the regularization terms:

#table(
  columns: (auto, auto, 1fr),
  align: left,
  table.header([*Case*], [*Strategy*], [*Resolution*]),
  [space–frequency, `Lq` only], [per sample], [one independent problem per frequency, in parallel (own $alpha$, $lambda$ and convergence)],
  [space–frequency, `Lpq` without `Lc`], [joint (blocks)], [common weights and parameter, but $bold(H)^sf(H) bold(H) + bold(D)$ block-diagonal: frequency-by-frequency solves in parallel],
  [space–time (dense), without `Lc`], [joint (dense)], [dense system of size $n_u n_t$, operator $bold(I) times.o bold(L)$],
  [`Lpq` with `Lc`], [assembled], [automatically vectorized problem (sparse block-diagonal $H$, operator $bold(L_c) times.o bold(L)$), sparse Cholesky],
)

Without `Lc`, the block-diagonal structure is always exploited and the frequencies are only coupled through the weights. With `Lc`, the term $bold(L)^sf(H) bold(D) bold(L)$ links neighboring frequencies (block-tridiagonal system for a 3-point operator) and the problem is solved as a whole with a sparse factorization.

= Linear systems

== Regime and Woodbury identity

The regime of the problem is a type parameter of the solver cache, and the method is selected by dispatch:

#table(
  columns: (auto,)*4,
  align: left,
  table.header([*Regime*], [*$bold(L)$*], [*Method*], [*System size*]),
  [$n_y >= n_u$], [any], [normal equations @eq-ir], [$n_u$],
  [$n_y < n_u$], [$bold(I)$], [Woodbury identity], [$n_y$],
  [$n_y < n_u$], [square, invertible], [Woodbury on $tilde(bold(H)) = bold(H L)^(-1)$], [$n_y$],
  [$n_y < n_u$], [rectangular], [normal equations ($bold(L)^sf(H) bold(D) bold(L)$ singular)], [$n_u$],
)

In the underdetermined regime, the $n_u times n_u$ system is replaced by an $n_y times n_y$ one. The solution of the weighted Tikhonov problem is computed with the push-through identity:

$
(bold(H)^sf(H) bold(H) + bold(D))^(-1) bold(H)^sf(H) bold(y) = bold(D)^(-1) bold(H)^sf(H) (bold(I) + bold(H) bold(D)^(-1) bold(H)^sf(H))^(-1) bold(y),
$

which only holds for a right-hand side of the form $bold(H)^sf(H) bold(y)$. The posterior quantities require $bold(A)^(-1)$ applied to arbitrary right-hand sides (columns of the identity for the covariances, perturbations for the samples), given by the Woodbury identity:

$
(bold(H)^sf(H) bold(H) + bold(D))^(-1) = bold(D)^(-1) - bold(D)^(-1) bold(H)^sf(H) (bold(I) + bold(H) bold(D)^(-1) bold(H)^sf(H))^(-1) bold(H) bold(D)^(-1).
$

Both identities share the factorization of the Hermitian positive definite matrix $bold(I) + bold(H) bold(D)^(-1) bold(H)^sf(H)$, of size $n_y$. They assume an identity smoothing operator. For a square invertible $bold(L)$, the change of variable $bold(v) = bold(L u)$ gives the standard form $tilde(bold(H)) = bold(H) bold(L)^(-1)$, to which they apply:

$
(bold(H)^sf(H) bold(H) + bold(L)^sf(H) bold(D) bold(L))^(-1) = bold(L)^(-1) (tilde(bold(H))^sf(H) tilde(bold(H)) + bold(D))^(-1) bold(L)^(-sf(H)).
$

For sparse operators (assembled problems), CHOLMOD is used and the symbolic analysis is reused from one iteration to the next. No inverse is ever formed explicitly: $bold(A)^(-1)$ is always applied through a factorization.

== Spectral decompositions

The parameter choice rules require the SVD of $bold(H) bold(W)^(-1 slash 2)$ ($bold(L) = bold(I)$) or the GSVD of $(bold(H), bold(W)^(1 slash 2) bold(L))$. The components of the null space of $bold(L)$ are not regularized; they are accounted for in the criteria. The decompositions are computed on the standard-form problem, so that the cost per evaluation of a criterion is negligible.

== Memory and allocations

A linear system object is built once per resolution. It precomputes everything that does not depend on the weights ($bold(H)^sf(H) bold(H)$, transpose of the global smoothing operator, standard form $bold(H) bold(L)^(-1)$) and preallocates its buffers; the fixed-point loop then works in place. The solvers are compiled for the concrete types of the problem (regime, smoothing operator, real or complex field) thanks to function barriers.

#bibliography("/refs.bib", title: [References], style: "ieee")
