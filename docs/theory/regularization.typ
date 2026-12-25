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
  [Regularization parameter], [fixed, or selected by a #link(<parameter-choice>)[rule] (L-curve, GCV, discrepancy principle, #sym.dots)], [adaptive, updated at each iteration from the residual and the penalty, no user input],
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

= Scale of the penalties and weights <penalty-scale>

All the formulations share the same convention, chosen so that a regularization parameter keeps the same meaning whatever the formulation, the exponent of the norm and the nature of the data: $lambda_g = tau_(s,g) slash tau_n$, the ratio of the precisions of the prior of group $g$ and of the noise.

== Origin of the scale

In the #link("bayesian.html#hierarchical-model")[Bayesian model], with $bold(r) = bold(y) - bold(H space.hair u)$ and $bold(v)_g = bold(L)_g bold(u)_g$, the likelihood is proportional to $exp(-c space.hair tau_n norm(bold(r))_2^2)$ and the prior of group $g$ to $exp(-phi_g tau_(s,g) cal(R)_g (bold(v)_g))$, where $c = 1 slash 2$ and $phi_g = 1 slash q_g$ for real data, $c = phi_g = 1$ for complex data. The exponent $q_g$ is that of the norm, the *outer* one for a mixed norm `Lpq`. For fixed precisions, the MAP estimate minimizes

$ -log p(bold(u) | bold(y)) = c space.hair tau_n norm(bold(r))_2^2 + sum_g phi_g tau_(s,g) cal(R)_g (bold(v)_g) + "const". $

Dividing by $c space.hair tau_n > 0$, which does not change the minimizer, gives

$ norm(bold(r))_2^2 + sum_g lambda_g s_g cal(R)_g (bold(v)_g), quad lambda_g = tau_(s,g) / tau_n, quad s_g = phi_g / c = cases(2 slash q_g & "for real data", 1 & "for complex data"). $ <eq-scale>

The scale is equal to 1 for $q_g = 2$, for real and complex data.

== Weights

The scale is included in the weights $bold(W)_g$ of the #link("algorithms.html#weights-from-the-optimality-condition")[IR algorithm], defined by $partial (s_g cal(R)_g) slash partial v_(i j)^* = W_(i j) v_(i j)$, where $partial slash partial v^*$ is the Wirtinger derivative for complex data and half the ordinary derivative for real data. Whatever the formulation, the weighted quadratic problem solved at each iteration is therefore

$ min_bold(u) norm(bold(y) - bold(H space.hair u))_2^2 + sum_g bold(v)_g^sf(H) bold(D)_g bold(v)_g, quad bold(D)_g = lambda_g bold(W)_g, $

i.e. $bold(D) = lambda bold(W)$ for a single parameter. Without damping, the weights are:

#table(
  columns: (auto, 1fr, 1fr),
  align: left,
  table.header([*Term*], [*Real data* ($s = 2 slash q$)], [*Complex data* ($s = 1$)]),
  [`Lq(q)`], [$abs(v_i)^(q - 2)$], [$q / 2 abs(v_i)^(q - 2)$],
  [`Lpq(p, q)`], [$S_i^(q slash p - 1) abs(v_(i j))^(p - 2)$], [$q / 2 S_i^(q slash p - 1) abs(v_(i j))^(p - 2)$],
)

with $S_i = sum_j abs(v_(i j))^p$. For the mixed norm, $cal(R) = sum_i S_i^(q slash p)$ and the chain rule gives, step by step:

$ (partial S_i) / (partial v_(i j)^*) = p / 2 abs(v_(i j))^(p - 2) v_(i j), $
$ (partial cal(R)) / (partial v_(i j)^*) = q / p S_i^(q slash p - 1) dot.c p / 2 abs(v_(i j))^(p - 2) v_(i j) = q / 2 S_i^(q slash p - 1) abs(v_(i j))^(p - 2) v_(i j). $

The inner exponent $p$ cancels out of the prefactor: only the outer exponent $q$ remains, as for the $ell_q$ norm, which is recovered for $p = q$. Multiplying by $s$ gives the prefactor $s q slash 2$, i.e. 1 for real data and $q slash 2$ for complex data. A consequence used below is:

$ bold(v)^sf(H) bold(W) bold(v) = (s q) / 2 sum_i S_i^(q slash p - 1) sum_j abs(v_(i j))^p = (s q) / 2 cal(R)(bold(v)). $ <eq-weighted-norm>

== Prior of a mixed norm <mixed-norm-prior>

The Bayesian formulation is not available for `Lpq`: its hyperparameters are not estimated. The parameter $lambda$ can nevertheless be read as $tau_s slash tau_n$, by giving each row $bold(v)_i$ of $bold(V) = bold(L U L_c^top)$, with $n$ columns, the prior:

$ p(bold(v)_i | tau_s) = (phi tau_s)^(k n slash q) / Z_(p,q) exp(-phi tau_s norm(bold(v)_i)_p^q), quad Z_(p,q) = integral exp(-norm(bold(x))_p^q) dif bold(x), $

the rows being independent, with $k = 1$ for real data and $k = 2$ for complex data. The normalization follows from the change of variable $bold(x) = (phi tau_s)^(1 slash q) bold(v)_i$: the norm $norm(dot)_p^q$ is homogeneous of degree $q$ and $bold(v)_i$ has $k n$ real dimensions, hence $dif bold(v)_i = (phi tau_s)^(-k n slash q) dif bold(x)$. The product of the priors of the rows is proportional to $exp(-phi tau_s norm(bold(V))_(p,q)^q)$, with the same factor $phi$ as an $ell_q$ norm, hence the same scale $s$. For $p = q$, the components of a row are independent and `Lpq(q, q)` is the prior of `Lq(q)`. For real data, `Lpq(2, 1)` leads to $1/2 norm(bold(r))_2^2 + lambda sum_i norm(bold(v)_i)_2$, the usual form of the group LASSO.

= Additive formulation <additive-formulation>

The additive formulation (`Additive(prior; λ)`) is the generalized Tikhonov regularization @Aucejo2014:

$ hat(bold(u)) = limits("argmin")_bold(u) norm(bold(y) - bold(H space.hair u))_2^2 + lambda space.hair s space.hair cal(R)(bold(u)), quad s = cases(2 slash q & "for real data", 1 & "for complex data"). $ <eq-additive>

The scale $s$ is that of @eq-scale, $q$ being the exponent of the norm (the outer one for a mixed norm `Lpq`). It gives $lambda$ the same meaning for real and complex data, the ratio $tau_s slash tau_n$ of the precisions of the prior and of the noise. For real data, the problem reads $1/2 norm(bold(y) - bold(H space.hair u))_2^2 + lambda / q space.hair cal(R)(bold(u))$, i.e. the usual form of the LASSO for $q = 1$. With the other usual form, $norm(bold(y) - bold(H space.hair u))_2^2 + lambda' cal(R)(bold(u))$, the parameters are related by $lambda' = s space.hair lambda$.

The meaning of $lambda$ is common to real and complex data, not its value: for $q eq.not 2$, the precision $tau_s$ is not defined in the same way in the two priors ($phi = 1 slash q$ or $1$). A complex problem with an $ell_q$ norm can be written as a real one, by grouping the real and imaginary parts of each component in an $ell_(2,q)$ norm: the two solutions are the same for $lambda_"complex" = (2 slash q) space.thin lambda_"real"$.

The parameter $lambda$ sets the balance between the data and the prior, since a small value favors the data (noisy, under-regularized solution), while a large one promotes the prior (over-smoothed or over-sparse solution). It has no universal value, since it depends on the noise level, on the scaling of $bold(H)$ and on the regularization term. It is either fixed by the user or selected by one of the #link(<parameter-choice>)[parameter choice rules] at each iteration of the #link("algorithms.html")[IR algorithm]. With groups, $s space.hair cal(R)$ becomes $sum_g s_g cal(R)_g$ and this parameter is common to all the groups.

For quadratic terms only, @eq-additive has the closed-form solution

$ hat(bold(u)) = (bold(H)^sf(H) bold(H) + lambda space.hair bold(L)^sf(H) bold(L))^(-1) bold(H)^sf(H) bold(y): $

a single linear solve is performed.

== Multi-parameter regularization

When the regularization term is split into groups, each group can receive its own parameter $lambda_g$:

$ hat(bold(u)) = limits("argmin")_bold(u) norm(bold(y) - bold(H space.hair u))_2^2 + sum_g lambda_g s_g cal(R)_g (bold(L)_g bold(u)_g). $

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

/ U-curve (`UCurve()`): minimizes the sum of the inverses of the residual and of the solution norms @KrawczykStando2007
  $ U(lambda) = 1 / (rho(lambda)) + 1 / (gamma_1^2 xi(lambda)), quad rho = norm(bold(y) - bold(H space.hair u)_lambda)_2^2, quad xi = norm(bold(W)^(1 slash 2) bold(L u)_lambda)_2^2. $
  The factor $gamma_1^2$, absent from the original paper, amounts to normalizing $bold(H)$ to a unit largest singular value: without it, the two terms have different units and the selected solution depends on them. The original paper locates the parameter by the curvature of $U$ near its left vertical branch; the result then depends on the scale of the plot, which is not specified: in linear scale, the curvature gives almost the same parameter as the minimum, and in logarithmic scale, the first maximum on the left is unstable at high noise levels. The minimum is therefore used here. It is reached for $rho = gamma_1 sqrt(lambda) space.hair xi$, a condition that does not involve the noise level: the rule over-regularizes, all the more as the noise is low.

/ Regińska's criterion (`Reginska(μ = 1.0)`): minimizes the product @Reginska1996
  $ Psi_mu (lambda) = rho(lambda) space.hair xi(lambda)^mu, quad mu > 0. $
  The minimum is the point of the L-curve in logarithmic scale whose tangent has a slope $-1 slash mu$, and verifies $lambda = mu space.hair rho slash xi$. For $mu = 1$ and quadratic terms, it is a fixed point of the #link(<multiplicative-formulations>)[multiplicative regularization].

/ Bayesian L-curve (`BayesianLCurve()`): gives a statistical meaning to the L-curve @Antoni2023. It is described in a #link(<bayesian-l-curve>)[dedicated section].

/ Morozov discrepancy principle (`Discrepancy(τ = 1.0)`): the largest parameter for which the residual does not exceed the noise level @Bauer2011
  $ norm(bold(y) - bold(H space.hair u)_lambda)_bold(R)^2 = tau^2 m, $
  where $m$ is the number of data, i.e. the expected value of $norm(bold(n))_bold(R)^2$, and $tau >= 1$ a safety factor. The residual increases with $lambda$: the solution is unique and is computed by bisection.

/ UPRE (`UPRE()`): minimizes an unbiased estimate of the predictive risk $op("E") norm(bold(H)(bold(u)_lambda - bold(u)))^2 slash m$ @Lin2008. For whitened data (unit noise variance),
  $ P(lambda) = 1/m norm(bold(y) - bold(H space.hair u)_lambda)_bold(R)^2 + 2/m op("tr")(bold(H H)_lambda^sharp) - 1. $

/ S-curve (`SCurve(level)`): the parameter for which the regularization term of the solution is equal to a level known a priori, $cal(R)(bold(L u)_lambda) = S$ @Kolehmainen2012 @Hamalainen2013. The level comes from a reference source, a previous reconstruction or an order of magnitude. The regularization term decreases with $lambda$: the equation is solved by bisection. With non-quadratic terms, the level is converted at each iteration into a value of $xi$, so that it is reached exactly at convergence.

The U-curve, Regińska's criterion and the Bayesian L-curve (criteria $J_1$ and $J_2$) are defined by an *interior* local minimum: $rho space.hair xi^mu$, for instance, tends to zero when $lambda -> infinity$, so that its global minimum is meaningless. This interior minimum may not exist, in particular for under-determined problems: the parameter of the L-curve is then used, and `solve` displays a warning. Likewise, the noise level of the discrepancy principle or the level of the S-curve may be out of reach. In both cases, `sol.hyper.rule_satisfied` is `false`.

=== Which rule to choose?

#table(
  columns: (auto, auto, 1fr),
  align: left,
  table.header([*Available information*], [*Rules*], [*Remarks*]),
  [Noise covariance `R`], [`Discrepancy`, `UPRE`], [the discrepancy principle is reliable if the noise level is accurate, and sensitive to its underestimation @Bauer2011; `UPRE` behaves like `GCV`, whose criterion does not need the noise level],
  [Level of the solution], [`SCurve`], [as reliable as the level],
  [None], [`LCurve`, `GCV`, `BayesEstimator`, `UCurve`, `Reginska`, `BayesianLCurve`], [the rules based on the L-curve may fail for low noise levels or very smooth solutions @Bauer2011 @Antoni2023; the U-curve tends to over-regularize; `GCV` (and `UPRE`) may occasionally select a much too small parameter. Compare several rules in case of doubt],
)

=== Bayesian L-curve <bayesian-l-curve>

The noise and prior precisions $tau_n$ and $tau_s$ are considered as nuisance parameters and integrated out @Antoni2023. The negative logarithms of the resulting marginal distributions define the two branches of an L-curve:

$ zeta(lambda) = -log Phi_n (c T; c m), quad eta(lambda) = -log Phi_s (c space.hair U; c K), quad Phi(x; n) = integral_0^infinity tau^n e^(-tau x) p(tau) dif tau, $

where $T$ and $U$ are the squared norms $rho$ and $xi$ in normalized units (data with a unit mean square, $gamma_1 = 1$), $K$ is the number of regularized components (rank of $bold(L)$) and $c = 1 slash 2$ for real data, $1$ for complex data. Contrary to the usual L-curve, the dimensions of the problem are taken into account. The *hyperprior* $p(tau)$ defines the scale of the curve (option `prior`):

#table(
  columns: (auto, 1fr, 1fr),
  align: left,
  table.header([*Hyperprior*], [*Branch, up to a constant*], [*Remarks*]),
  [`GammaPrior()`], [$(alpha + n) log(beta + x)$], [default, with $alpha = beta = 0$ (Jeffreys): logarithmic scale. A positive rate $beta_n$ prevents $lambda$ from collapsing at low noise levels],
  [`InverseGammaPrior()`], [$(n - alpha)/2 log x - log K_(n - alpha)(2 sqrt(beta x))$], [$K_nu$: modified Bessel function of the second kind],
  [`SquareRootPrior(τn, τs)`], [$2 sqrt(n tau x)$], [square-root scale, $tau$ being a guess value of the precision],
)

The corner is located by one of four *criteria* (option `criterion`), the primes denoting the derivatives with respect to $log lambda$:

#table(
  columns: (auto, 1fr, 1fr),
  align: left,
  table.header([*Criterion*], [*Definition*], [*Interpretation*]),
  [`MarginalMAP()`], [minimum of $J_1 = zeta + eta$], [default: most probable solution; tangent of slope $-1$],
  [`MaximumCurvature()`], [maximum of $kappa = (zeta' eta'' - zeta'' eta') slash (zeta'^2 + eta'^2)^(3 slash 2)$], [geometric corner],
  [`MinimumSpeed()`], [minimum of $J_2 = zeta'^2 + eta'^2$], [solution the least sensitive to $lambda$],
  [`MaximumAngularSpeed()`], [maximum of $J_3 = (zeta' eta'' - zeta'' eta') slash (zeta'^2 + eta'^2)$], [parameter the least sensitive to the relative weight of the branches],
)

With the default options, $J_1 prop m log rho + K log xi$: this is Regińska's criterion with $mu = K slash m$, and $lambda = K rho slash (m xi)$. The three other criteria involve derivatives and fluctuate more with $lambda$. For non-quadratic terms, the curve is that of the weighted problem of each iteration; with Jeffreys hyperprior, the result is that of the generalized Gaussian prior. Since $xi = (s q slash 2) space.thin cal(R)(bold(L u))$ (see @eq-weighted-norm), $lambda = K rho slash (m space.hair cal(R)(bold(L u)))$ for real data and $lambda = 2 K rho slash (q space.hair m space.hair cal(R)(bold(L u)))$ for complex data, up to the damping of the weights.

=== Initialization rules

Two rules are only used to *initialize* the iterative algorithms, including those of the multiplicative formulations (keyword `init` of `solve`):

/ Heuristic (`Heuristic()`): the geometric mean of the extreme eigenvalues of $(bold(H L)^(-1))^sf(H) (bold(H L)^(-1))$, i.e. of the extreme admissible values of the parameter @Aucejo2017 @Aucejo2018b. For sparse operators, the eigenvalues are estimated by power iterations without assembling the matrix.

/ $lambda_"max"$ (`LambdaMax()`): $lambda = norm(2 bold(H)^sf(H) bold(y))_infinity$, the smallest value for which the $ell_1$-regularized solution of a complex problem is zero @Kim2007 (twice the smallest one for real data, with the convention of @eq-additive).

= Multiplicative formulations <multiplicative-formulations>

The multiplicative regularization removes the choice of the regularization parameter by multiplying the data fidelity and the regularization term @Aucejo2017 @Aucejo2018a:

$ hat(bold(u)) = limits("argmin")_bold(u) space J(bold(u)) = limits("argmin")_bold(u) space norm(bold(y) - bold(H space.hair u))_2^2 dot cal(R)(bold(u)). $ <eq-omr>

Let $rho = norm(bold(y) - bold(H space.hair u))_2^2$. The first-order optimality condition is $nabla_(bold(u)^*) J = bold(0)$ (gradient with respect to $bold(u)^*$: Wirtinger gradient for complex data, half the ordinary gradient for real data). The product rule gives:

$ nabla_(bold(u)^*) J = cal(R) space.hair nabla_(bold(u)^*) rho + rho space.hair nabla_(bold(u)^*) cal(R), quad nabla_(bold(u)^*) rho = -bold(H)^sf(H) (bold(y) - bold(H space.hair u)). $

By definition of the #link(<penalty-scale>)[weights], $nabla_(bold(u)^*) (s cal(R)) = bold(L)^sf(H) bold(W L u)$, i.e. $nabla_(bold(u)^*) cal(R) = bold(L)^sf(H) bold(W L u) slash s$. Dividing the condition by $cal(R) > 0$ gives:

$ (bold(H)^sf(H) bold(H) + alpha space.hair bold(L)^sf(H) bold(W L)) bold(u) = bold(H)^sf(H) bold(y), quad alpha = (norm(bold(y) - bold(H space.hair u))_2^2) / (s space.hair cal(R)(bold(u))). $ <eq-alpha>

The problem is thus equivalent to an additive regularization whose parameter $alpha$ is *adaptive*. The regularization parameter $alpha$ is updated at each iteration from the current residual and penalty, without any user input. Since multiplying $cal(R)$ by a constant does not change the minimizer of @eq-omr, the result does not depend on the scaling of the regularization term either. This is the *ordinary multiplicative regularization* (OMR), `Multiplicative(prior)`. It extends to space–frequency mixed norms @Aucejo2018b @Aucejo2020b and to the space–time domain @Aucejo2019b.

With groups, the penalties are summed with their scales, which gives a common parameter for all the groups:

$ hat(bold(u)) = limits("argmin")_bold(u) norm(bold(y) - bold(H space.hair u))_2^2 dot sum_g s_g cal(R)_g (bold(L)_g bold(u)_g), quad alpha = (norm(bold(y) - bold(H space.hair u))_2^2) / (sum_g s_g cal(R)_g (bold(L)_g bold(u)_g)). $ <eq-omr-groups>

== Multi-parameter multiplicative regularization <mpmr>

With groups, the *multi-parameter multiplicative regularization* (MPMR), `Multiplicative(Groups(…); multiparameter = true)`, multiplies the group penalties instead of summing them @Aucejo2020a:

$ hat(bold(u)) = op("argmin")_bold(u) norm(bold(y) - bold(H space.hair u))_2^2 dot product_g cal(R)_g (bold(L)_g bold(u)_g). $

Dividing the optimality condition by $product_h cal(R)_h$ now yields

$ -bold(H)^sf(H) (bold(y) - bold(H space.hair u)) + sum_g rho / cal(R)_g nabla_(bold(u)^*) cal(R)_g = bold(0), quad nabla_(bold(u)^*) cal(R)_g = 1 / s_g bold(L)_g^sf(H) bold(W)_g bold(L)_g bold(u)_g, $

i.e. one adaptive parameter per group:

$ alpha_g = norm(bold(y) - bold(H space.hair u))_2^2 / (s_g cal(R)_g (bold(L)_g bold(u)_g)), quad bold(D)_g = alpha_g bold(W)_g, $ <eq-alpha-g>

so that each region is regularized according to its own penalty, without having to tune several parameters by hand. In this case, $bold(D)$ is not proportional to $bold(W)$: the relation $bold(D)_g = alpha_g bold(W)_g$ holds group by group.

== Role of the scale <multiplicative-scale>

The multiplicative criteria do not require the scale $s$. It is a choice of normalization, kept so that $bold(W)$ has the same definition in all the formulations and that $alpha$ can be read as $tau_s slash tau_n$, like the parameter $lambda$ of the additive formulation. Its effect depends on the case:

#table(
  columns: (auto, 1fr, 1fr),
  align: left,
  table.header([*Case*], [*Parameter*], [*Matrix $bold(D)$ and solution*]),
  [Single term, or groups of same exponent (OMR)], [divided by $s$], [independent of $s$],
  [MPMR], [each $alpha_g$ divided by $s_g$], [independent of the $s_g$],
  [OMR, groups of different exponents, real data], [@eq-omr-groups], [*depend on the $s_g$*],
  [Complex data], [$s_g = 1$: no effect], [$s_g = 1$: no effect],
)

- For a single term and for the MPMR, the scale of the parameter compensates that of the weights: $alpha_g bold(W)_g = (rho slash cal(R)_g) (bold(W)_g slash s_g)$, where $bold(W)_g slash s_g$ are the weights of $cal(R)_g$ alone. Equivalently, $product_g s_g cal(R)_g$ is $product_g cal(R)_g$ up to a constant factor.
- For the OMR with real data and groups of different exponents, the scales set the relative weights of the groups. The sum $sum_g s_g cal(R)_g$ is, up to the factor $c space.hair tau_s$, the term of the prior in the Bayesian model when all the groups share the same precision $tau_s$.

Without the scale, i.e. with the weights of $cal(R)$ alone, @eq-alpha becomes the usual parameter $alpha' = norm(bold(y) - bold(H space.hair u))_2^2 slash cal(R)(bold(u))$, with $alpha' = s space.hair alpha$.

#calepin.elements.callout(kind: "note", title: [Limit of the Bayesian reading])[
Reading $alpha$ as $tau_s slash tau_n$ does not make the multiplicative criterion a Bayesian MAP estimate. At the solution, the additive problem of parameter $alpha$ has the same optimality condition, and is the MAP problem for precisions of ratio $alpha$. But this ratio results from the product of the two terms, not from the estimation of the precisions by the #link("bayesian.html#hyperparameter-updates")[Bayesian formulation].
]

#calepin.elements.callout(kind: "tip")[
The multiplicative formulations require no parameter choice rule, but they still benefit from a good initial solution. By default, the IR algorithm starts from a Tikhonov solution whose parameter is given by the `init` keyword of `solve`; `init` can also be a solution already computed (`InverseSolution`), e.g. with another formulation.
]

#bibliography("/refs.bib", title: [References], style: "ieee")
