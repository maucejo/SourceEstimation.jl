#import "/.calepin/calepin.typ" as calepin
#import "/_lib/ui.typ": *
#show: math-html

#set document(title: [Regularization])
#metadata((description: "Regularization terms, additive and multiplicative formulations, and regularization parameter choice rules.")) <website-metadata>

#set math.equation(numbering: n => numbering("(1)", n), supplement: "Eq.")

#title()

Regularization aims at restoring the well-posedness of the #link("inverse-problems.html")[inverse problem] by adding prior knowledge on the sources. In `SourceEstimation.jl`, a regularization is made of a *data fidelity* term $cal(F)(bold(y) - bold(H space.hair u))$, that measures the discrepancy between the observed and predicted data, a *regularization term* $cal(R)(bold(u))$, that encodes the prior information on the sources, and a *formulation* combining them.

= Additive vs multiplicative formulations

The data fidelity and regularization terms pull the solution in opposite directions: the former towards the data, at the risk of amplifying the noise, the latter towards the prior, at the risk of ignoring the data. The formulation decides how this compromise is struck. Two formulations are available:

- the #link(<additive-formulation>)[*additive* formulation] (`Additive`) sums the two terms, $cal(F) + lambda space.hair cal(R)$, weighted by a regularization parameter $lambda$ that must be fixed or selected;
- the #link(<multiplicative-formulations>)[*multiplicative* formulation] (`Multiplicative`) multiplies them, $cal(F) dot cal(R)$: no regularization parameter appears, it is computed from the solution itself.

Both share the same regularization terms and the same #link("algorithms.html")[computational kernel] (an iteratively reweighted algorithm, in which the penalty of each group is weighted by a regularization parameter). They differ in the way these parameters are obtained and, when the regularization term is split into several groups, in their number:

#table(
  columns: (auto, 1fr, 1fr),
  align: left,
  table.header([], [*Additive*], [*Multiplicative*]),
  [Regularization parameter], [fixed, or selected by a rule (L-curve, GCV, Bayesian estimator)], [adaptive, updated at each iteration from the residual and the penalty, no user input],
  [Several groups], [a common parameter, or one fixed parameter per group (multi-parameter regularization)], [a common adaptive parameter (sum of the penalties, OMR), or one per group (product of the penalties, MPMR)],
  [Scaling of $cal(R)$], [changes the solution (to be compensated by $lambda$)], [no effect on the solution],
  [Quadratic terms], [closed-form solution, single linear solve], [iterative resolution],
)

A third way to obtain the parameter is to treat it as a random variable and to estimate it jointly with the sources. This idea is at the core of the #link("bayesian.html")[Bayesian formulation] (`Bayesian`), in which $lambda$ is the ratio of the prior and noise precisions.

= Data fidelity term

In `SourceEstimation.jl`, the noise is assumed Gaussian and centered (real Gaussian for real data, circular complex Gaussian for complex data) with a known covariance matrix $bold(R)$, symmetric (Hermitian for complex data) and positive definite (up to a scale factor, see the #link("bayesian.html")[Bayesian formulation]). The data fidelity term is then the weighted least-squares term (squared Mahalanobis distance):

$ cal(F)(bold(y) - bold(H space.hair bold(u))) = norm(bold(y) - bold(H u))_bold(R)^2 = (bold(y) - bold(H space.hair u))^H bold(R)^(-1) (bold(y) - bold(H space.hair u)). $

It is handled once and for all by *whitening*. With any factorization $bold(R) = bold(C) bold(C)^sf(H)$, the data fidelity reads $norm(bold(C)^(-1) (bold(y) - bold(H u)))_2^2$, so that the substitutions $bold(H) <- bold(C)^(-1) bold(H)$, $bold(y) <- bold(C)^(-1) bold(y)$ turn the noise covariance into the identity. For a diagonal $bold(R)$, $bold(C) = bold(R)^(1 slash 2)$ is the diagonal matrix of the noise standard deviations. When the measurement channels are correlated, $bold(R)$ is full and its square root is not obtained entry by entry: `SourceEstimation.jl` then uses the lower-triangular Cholesky factor $bold(C)$ of $bold(R)$, which plays the role of $bold(R)^(1 slash 2)$ and is cheaper to compute and to apply (triangular solves) than the symmetric square root. Both factors give the same whitened problem up to an orthogonal transformation of the data, hence the same solution.

In `SourceEstimation.jl`, $bold(R)$ is given by the keyword `R` of `solve`, in one of the following forms:

- `σ² * I`: the same variance $sigma^2$ for all the data;
- one variance per datum: a vector of length `length(y)`, a matrix of the size of `y`, or the corresponding `Diagonal` matrix;
- for space–frequency and space–time problems, whose data form an $n_y times n_s$ matrix, one variance per measurement point, the same for all the samples (frequencies or time steps): a vector of length $n_y$, or an $n_y times n_y$ `Diagonal` matrix;
- correlated measurement channels: a full $n_y times n_y$ covariance of the measurement points, the same for all the samples, or a vector of $n_s$ such matrices, one per frequency (the cross-spectral matrix of the noise generally depends on the frequency);
- a full covariance of all the data, of size `length(y) × length(y)` in the order of `vec(y)`, for single-frequency, space–time and assembled problems. For a space–frequency problem, a covariance correlating the frequencies would couple their problems: only the covariances of the measurement points are accepted.

A full matrix of the size of `y` is read as one variance per datum; wrap it in `Symmetric` or `Hermitian` to give a covariance when $n_y = n_s$.

Without `R`, the noise covariance is taken as the identity.

In the rest of the theory pages, $bold(H)$ and $bold(y)$ denote the whitened operator and data, so that the data fidelity term reduces to $cal(F)(bold(y) - bold(H space.hair u)) = norm(bold(y) - bold(H space.hair u))_2^2$.

= Regularization terms

== $ell_q$ norms

The basic term is the $ell_q$ (quasi-)norm of a linear transform of the unknown ($|dot|$ is the absolute value for real data, the modulus for complex data),

$ cal(R)(bold(u)) = norm(bold(L u))_q^q = sum_i abs((bold(L u))_i)^q, quad 0 < q <= 2, $

implemented by `Lq(q; L = I)`. The shape parameter $q$ encodes the nature of the sources @Aucejo2014:

- $q = 2$ (Tikhonov) promotes *distributed* fields, with energy spread over many points;
- $q = 1$ (LASSO) promotes *sparse* fields, i.e. localized sources;
- $q < 1$ promotes even sparser fields, at the cost of a non-convex problem.

The operator $bold(L)$ is the identity by default. Finite-difference operators (`diff_operator`) penalize the derivatives of the field, i.e. promote smooth distributions. For a matrix unknown, $bold(L)$ acts on the rows (space dimension).

== Mixed norms <mixed-norms>

For space–frequency or space–time problems, the mixed norm $ell_(p,q)$ (`Lpq(p, q; L = I, Lc = nothing)`) exploits the joint structure of the unknown @Aucejo2018b @Aucejo2020b:

$ cal(R)(bold(U)) = norm(bold(L U L_c^top))_(p,q)^q = sum_i (sum_j abs((bold(L U L_c^top))_(i j))^p)^(q slash p). $

The inner exponent $p$ acts on each row, i.e. on the spectrum (or time history) of each point, and the outer exponent $q$ on the spatial distribution. `Lpq(2, 0.5)` describes broadband ($p = 2$) and localized ($q = 0.5$) sources, `Lpq(1, 2)` narrow-band distributed ones. The operator $L_c$ acts on the columns, e.g. along the frequencies to promote continuous spectra. On $"vec"(U)$, the global operator is a Kronecker product,

$ (bold(L_c) times.o bold(L)) "vec"(bold(U)) = "vec"(bold(L U L_c^top)), $

which is the operator of MSSP 2018 (see Eq. (15)) with $bold(L) = bold(L_s)$ and $bold(L_c) = bold(L_f)$ @Aucejo2018b.

== Groups

When the structure contains regions of different natures, `Groups(rows₁ => term₁, …)` defines a region-wise regularization term @Aucejo2016 @Aucejo2020a,

$ cal(R)(bold(u)) = sum_g cal(R)_g (bold(L)_g bold(u)_g), $

where $bold(u)_g$ gathers the rows of the group $g$ and each group has its own term (`Lq` or `Lpq`) and operator $bold(L)_g$. The groups must form a partition of the rows. The operators $bold(L)_g$ are assembled once into a global sparse operator. When they are all set to the identity, no matrix is created.

= Additive formulation <additive-formulation>

The additive formulation (`Additive(prior; λ)`) is the generalized Tikhonov regularization @Aucejo2014:

$ hat(bold(u)) = limits("argmin")_bold(u) norm(bold(y) - bold(H space.hair u))_2^2 + lambda space.hair cal(R)(bold(u)). $ <eq-additive>

The parameter $lambda$ sets the balance between the data and the prior, since a small value favors the data (noisy, under-regularized solution), while a large one promotes the prior (over-smoothed or over-sparse solution). It has no universal value, since it depends on the noise level, on the scaling of $bold(H)$ and on the regularization term. It is either fixed by the user or selected by one of the #link(<parameter-choice>)[parameter choice rules] at each iteration of the #link("algorithms.html")[IR algorithm]. With groups, $cal(R) = sum_g cal(R)_g$ and this parameter is common to all the groups.

For quadratic terms only, @eq-additive has the closed-form solution

$ hat(bold(u)) = (bold(H)^sf(H) bold(H) + lambda space.hair bold(L)^sf(H) bold(L))^(-1) bold(H)^sf(H) bold(y): $

a single linear solve is performed.

== Multi-parameter regularization

When the regularization term is split into groups, each group can receive its own parameter $lambda_g$:

$ hat(bold(u)) = limits("argmin")_bold(u) norm(bold(y) - bold(H space.hair u))_2^2 + sum_g lambda_g cal(R)_g (bold(L)_g bold(u)_g). $

This *multi-parameter* regularization is obtained by passing a vector `λ`, with one value per group. The parameter choice rules below select a single parameter: the $lambda_g$ must therefore be fixed by the user. For quadratic terms only, the closed-form solution becomes

$ hat(bold(u)) = (bold(H)^sf(H) bold(H) + bold(L)^sf(H) bold(Lambda) bold(L))^(-1) bold(H)^sf(H) bold(y), $

with $bold(Lambda)$ the diagonal matrix of the $lambda_g$. The #link(<mpmr>)[multi-parameter multiplicative regularization] avoids this manual tuning.

#calepin.elements.callout(kind: "warning")[
Selecting the $lambda_g$ automatically is not available yet. Choosing each $lambda_g$ from the whole data fidelity term and the penalty of its group only, the other groups keeping their current parameters, is the natural extension of the rules, but it raises several difficulties: the fast spectral formulas of the single-parameter rules no longer apply (the solution must be recomputed for each tested value), the GCV and Bayesian criteria have to be re-derived, and the coupled update of the parameters is not guaranteed to converge.
]

== Parameter choice rules <parameter-choice>

All the rules work on the spectral description of the weighted quadratic problem $min_bold(u) norm(bold(y) - bold(H space.hair u))_2^2 + lambda norm(bold(W)^(1 slash 2) bold(L u))_2^2$ solved at each iteration, namely SVD of $bold(H W)^(-1 slash 2)$ if $bold(L) = bold(I)$, generalized SVD (GSVD) of the pair $(bold(H), bold(W)^(1 slash 2) bold(L))$ otherwise. Let $gamma_i$ denote the (generalized) singular values and $beta_i$ the coefficients of the data in the corresponding basis. The criteria are minimized in $t = log_10 lambda$ by a grid search refined by Brent's method.

/ L-curve (`LCurve()`): the parametric curve $(hat(rho)(lambda), hat(xi)(lambda))$, with $hat(rho)(lambda) = log norm(bold(y) - bold(H space.hair u)_lambda)_2^2$ and $hat(xi)(lambda) = log norm(bold(W)^(1 slash 2) bold(L u)_lambda)_2^2$, has the shape of an "L"; its corner, the point of maximum curvature, balances the residual and the solution norms @Hansen1993. The signed curvature of this curve is
  $ kappa(lambda) = (hat(rho)'(lambda) hat(xi)''(lambda) - hat(rho)''(lambda) hat(xi)'(lambda)) / (hat(rho)'(lambda)^2 + hat(xi)'(lambda)^2)^(3 slash 2), $
  where the primes denote the derivatives with respect to $lambda$.
  When $lambda$ increases, the curve first goes down (the solution norm decreases), then to the right (the residual increases): $kappa$ is positive at the corner, and negative where the curve is concave, at strong regularization. The rule maximizes $kappa$. A change of units only translates the curve in logarithmic scale, so that the selected solution does not depend on the units of $bold(y)$ and $bold(H)$: multiplying $bold(H)$ by $b$ multiplies $lambda$ by $b^2$.

  #calepin.elements.callout(kind: "note", title: [Implemented formula])[
  The second derivatives are not computed. Let $rho = norm(bold(y) - bold(H space.hair u)_lambda)_2^2$ and $xi = norm(bold(W)^(1 slash 2) bold(L u)_lambda)_2^2$ denote the squared norms, so that $hat(rho)' = rho' slash rho$ and $hat(xi)' = xi' slash xi$. Since $bold(u)_lambda$ minimizes $rho + lambda xi$, the derivatives satisfy $rho' = -lambda xi'$ and $rho'' = -xi' - lambda xi''$. The terms in $xi''$ then cancel out and, with $xi' < 0$, the curvature becomes
  #math.equation(block: true, numbering: none, $ kappa(lambda) = (xi rho) / abs(xi') dot (xi rho + lambda xi' rho + lambda^2 xi xi') / (lambda^2 xi^2 + rho^2)^(3 slash 2), $)
  where the three quantities are sums over the (generalized) singular values:
  #math.equation(block: true, numbering: none, $ xi = sum_i (gamma_i^2 abs(beta_i)^2) / (gamma_i^2 + lambda)^2, quad xi' = -2 sum_i (gamma_i^2 abs(beta_i)^2) / (gamma_i^2 + lambda)^3, quad rho = sum_i (lambda^2 abs(beta_i)^2) / (gamma_i^2 + lambda)^2 + delta_0, $)
  $delta_0$ being the squared norm of the component of the data that no solution can reproduce. The code uses the logarithms of the norms instead of those of their squares: this multiplies $kappa$ by 2 and does not change the selected $lambda$. Brent's method minimizes $-kappa$.
  ]

/ Generalized cross-validation (`GCV()`): minimizes the predictive error estimate @Golub1979
  $ G(lambda) = norm(bold(y) - bold(H space.hair u)_lambda)_2^2 / (op("tr")(bold(I) - bold(H H)_lambda^sharp)^2), $
  where $bold(H)_lambda^sharp$ is the regularized inverse.

/ Bayesian estimator (`BayesEstimator()`): maximizes the marginal posterior of the regularization parameter, i.e. minimizes @Pereira2015
  $ J_"MAP" (lambda) = sum_(i=1)^N log(gamma_i^2 + lambda) + (N - 2) log hat(alpha)(lambda), quad hat(alpha)(lambda) = 1/N sum_(i=1)^N (|beta_i|^2) / (gamma_i^2 + lambda), $
  where $N$ is the number of data and $hat(alpha)$ the most probable variance of the prior. For an over-determined problem, the components of the data outside the range of $bold(H)$ have a zero singular value ($gamma_i = 0$): they only contain noise and help to determine its level, hence $lambda$. The components left unregularized by $bold(L)$ (null space) are excluded from the sums and from $N$.

Two rules are only used to *initialize* the iterative algorithms, including those of the multiplicative formulations (keyword `init` of `solve`):

/ Heuristic (`Heuristic()`): the geometric mean of the extreme eigenvalues of $(bold(H L)^(-1))^H (bold(H L)^(-1))$, i.e. of the extreme admissible values of the parameter @Aucejo2017 @Aucejo2018b. For sparse operators, the eigenvalues are estimated by power iterations without assembling the matrix.

/ $lambda_"max"$ (`LambdaMax()`): $lambda = norm(2 bold(H)^H bold(y))_infinity$, the smallest value for which the $ell_1$-regularized solution is zero @Kim2007.

= Multiplicative formulations <multiplicative-formulations>

The multiplicative regularization removes the choice of the regularization parameter by multiplying the data fidelity and the regularization term @Aucejo2017 @Aucejo2018a:

$ hat(bold(u)) = limits("argmin")_bold(u) J(bold(u)) = norm(bold(y) - bold(H space.hair u))_2^2 dot cal(R)(bold(u)). $ <eq-omr>

Writing the first-order optimality condition $nabla_(bold(u)^*) J = bold(0)$ (gradient with respect to $bold(u)^*$: Wirtinger gradient for complex data, half the ordinary gradient for real data) with $nabla_(bold(u)^*) cal(R) = bold(L)^H bold(W L u)$ (see the #link("algorithms.html")[IR weights]) gives

$ (bold(H)^H bold(H) + alpha space.hair bold(L)^H bold(W L)) bold(u) = bold(H)^H bold(y), quad alpha = (norm(bold(y) - bold(H space.hair u))_2^2) / (cal(R)(bold(u))). $

The problem is thus equivalent to an additive regularization whose parameter $alpha$ is *adaptive*. The regularization parameter $alpha$ is updated at each iteration from the current residual and penalty, without any user input. Since multiplying $cal(R)$ by a constant does not change the minimizer of @eq-omr, the result does not depend on the scaling of the regularization term either. This is the *ordinary multiplicative regularization* (OMR), `Multiplicative(prior)`, with $cal(R) = sum_g cal(R)_g$ for groups, i.e. a common parameter for all the groups. It extends to space–frequency mixed norms @Aucejo2018b @Aucejo2020b and to the space–time domain @Aucejo2019b.

== Multi-parameter multiplicative regularization <mpmr>

With groups, the *multi-parameter multiplicative regularization* (MPMR), `Multiplicative(Groups(…); multiparameter = true)`, multiplies the group penalties instead of summing them @Aucejo2020a:

$ hat(bold(u)) = op("argmin")_bold(u) norm(bold(y) - bold(H space.hair u))_2^2 dot product_g cal(R)_g (bold(L)_g bold(u)_g). $

The optimality condition now yields one adaptive parameter per group:

$ alpha_g = norm(bold(y) - bold(H space.hair u))_2^2 / (cal(R)_g (bold(L)_g bold(u)_g)), $

so that each region is regularized according to its own penalty, without having to tune several parameters by hand.

#calepin.elements.callout(kind: "tip")[
The multiplicative formulations require no parameter choice rule, but they still benefit from a good initial solution. By default, the IR algorithm starts from a Tikhonov solution whose parameter is given by the `init` keyword of `solve`; `init` can also be a solution already computed (`InverseSolution`), e.g. with another formulation.
]

#bibliography("/refs.bib", title: [References], style: "ieee")
