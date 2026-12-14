#import "/.calepin/calepin.typ" as calepin
#import "/_lib/ui.typ": *
#show: math-html

#set document(title: [Bayesian regularization])
#metadata((description: "Hierarchical Bayesian model, optimal Bayesian regularization and relevance vector regression.")) <website-metadata>

#set math.equation(numbering: n => numbering("(1)", n), supplement: "Eq.")

#title()

The Bayesian framework gives a probabilistic reading of regularization: the regularization term is the negative logarithm of a *prior* distribution on the sources, and the regularized solution is the *maximum a posteriori* (MAP) estimate. Going one step further, the hyperparameters — noise level, prior precision, prior shape — can be treated as random variables and estimated from the data @Aucejo2016 @Aucejo2018c @Aucejo2019a.

= Hierarchical model

The formulation `Bayesian(prior; τn, τs, q)` is built on the following hierarchical model.

/ Likelihood: the noise is Gaussian with covariance $bold(R) slash tau_n$, where $bold(R)$ is the (whitening) covariance given to `solve`. The meaning of $tau_n$ depends on whether $bold(R)$ is provided:
  - without $bold(R)$, the covariance is $bold(I) slash tau_n$ and $tau_n$ is the *noise precision*, i.e. the inverse of the noise variance, estimated by default;
  - with $bold(R)$, $tau_n$ is a dimensionless *scale factor* of the noise covariance: $tau_n = 1$ (default) when $bold(R)$ is the exact covariance, or estimated when $bold(R)$ only gives the relative variances of the data.

/ Prior: for each group $g$, the components of $bold(v)_g = bold(L)_g bold(u)_g$ follow a *generalized Gaussian* distribution of shape $q_g$ and precision $tau_(s,g)$. The shape $q_g = 2$ gives a Gaussian prior, $q_g = 1$ a Laplace prior.

/ Hyperpriors: weakly informative Gamma distributions on the precisions and the shapes.

In its more general form, the joint posterior reads:

$ p(bold(u), tau_n, bold(tau_s), bold(q) | y) prop p(y | bold(u), tau_n) space.hair p(tau_n) product_(g = 1)^G p(bold(u)_g | tau_(s,g), q_g) space.hair p(tau_(s,g)) space.hair p(q_g), $
where $bold(tau_s) = [tau_(s,1), dots, tau_(s,G)]$ and $bold(q) = [q_1, dots, q_G]$.

Real and complex (circular) data lead to different distributions:

#table(
  columns: (auto, 1fr, 1fr),
  align: left,
  table.header([], [*Real data*], [*Complex data (circular)*]),
  [Likelihood], [$(tau_n slash 2 pi)^(N slash 2) exp(-tau_n norm(bold(r))^2 slash 2)$], [$(tau_n slash pi)^N exp(-tau_n norm(bold(r))^2)$],
  [Prior (per component)], [$prop exp(-(tau_s slash q) |bold(v)|^q)$], [$prop exp(-tau_s |bold(v)|^q)$],
  [MAP in $bold(u)$], [$1/2 norm(bold(y) - bold(H u))_R^2 + sum_g lambda_g / q_g norm(bold(L)_g bold(u)_g)_(q_g)^(q_g)$], [$norm(bold(y) - bold(H u))_R^2 + sum_g lambda_g norm(bold(L)_g bold(u)_g)_(q_g)^(q_g)$],
)

with $bold(r) = bold(y) - bold(H u)$ and $lambda_g = tau_(s,g) slash tau_n$. For a fixed set of hyperparameters, the MAP estimate is thus an #link("regularization.html")[additive regularization] whose parameters are the ratios of the prior and noise precisions.

== Complex data: circular prior

For complex data, each component $v_i$ of $bold(v)_g$ is a complex number, i.e. a random variable on the plane $bb(C) tilde.eq bb(R)^2$, and a generalized Gaussian distribution on $bb(C)$ is not uniquely defined. `SourceEstimation.jl` uses the *circular* generalized Gaussian distribution, whose density depends only on the modulus of $v$ (it is invariant under the rotations $v -> e^(i theta) v$):

$ p(v_i | tau_s, q) = (q space.hair tau_s^(2 slash q)) / (2 pi space.hair Gamma(2 slash q)) exp(-tau_s abs(v_i)^q). $

The independence of the components only makes the multivariate distribution the product of these densities; the circularity assumption is what yields a penalty on the modulus, $norm(bold(v)_g)_(q_g)^(q_g)$, the one handled by the #link("algorithms.html")[IR weights]. Two consequences:

- the normalization is computed over the plane, i.e. two real dimensions: each component contributes a factor $tau_s^(2 slash q)$, against $tau_s^(1 slash q)$ for real data. This is the origin of the terms $2 M_g slash q_g$ and $Gamma(2 slash q_g)$ in the #link(<hyperparameter-updates>)[updates of the hyperparameters];
- for $q != 2$, the real and imaginary parts of $v$ are *not* independent. The Gaussian case $q = 2$, the circular complex normal distribution of precision $tau_s$, is the only one where they are. By symmetry, they are nevertheless always uncorrelated: they are dependent, but $bb(E)[op("Re")(v) op("Im")(v)] = 0$.

#calepin.elements.callout(kind: "note")[
In Ref.~@Aucejo2019a, the sources are assumed to be real random vectors for practical reasons: the prior is the real generalized Gaussian distribution, of normalization $tau_(s,g)^(M_g slash q_g)$, applied to the complex sources. Read as a density of $v$ on $bb(C)$, it is not normalized, since $integral_(bb(C)) (q tau^(1 slash q)) / (2 Gamma(1 slash q)) e^(-tau abs(v_i)^q) dif A = (pi Gamma(2 slash q)) / (Gamma(1 slash q) tau^(1 slash q))$ depends on $tau$ and $q$. It is nevertheless the exact model in which the modulus $rho = abs(v)$ follows the half generalized Gaussian distribution $p(rho) = (q tau^(1 slash q)) / Gamma(1 slash q) e^(-tau rho^q)$, i.e. the law of $abs(x)$ for a real generalized Gaussian $x$, and the phase is uniform on $[0, 2 pi)$, the MAP being computed in polar coordinates $(rho, theta)$.

Both models belong to the family of circular priors whose modulus follows a generalized gamma distribution $p(rho) prop rho^(d-1) e^(-tau rho^q)$: $d = 1$ for the paper, $d = 2$ for the circular generalized Gaussian distribution used here (`prior_dimension`), whose MAP is taken in Cartesian coordinates, i.e. with respect to the same measure as the likelihood. For $q_g = 2$, the circular prior is a complex normal distribution, like the noise, so that $lambda_g = sigma_n^2 slash sigma_v^2$ with $sigma_v^2 = bb(E)|v|^2$ and $sigma_n^2$ the noise variance, whereas the paper's model gives half this value.
]

= Optimal Bayesian regularization <hyperparameter-updates>

The default algorithm, `MAP()`, maximizes the joint posterior by alternating closed-form updates of the hyperparameters and an IR step on $u$ @Aucejo2019a. With $M_g$ components in group $g$ and Gamma hyperpriors of parameters $(a, b)$, the updates read, for real data,

$
tau_n = (N + 2(a - 1)) / (norm(r)_2^2 + 2b), quad
tau_(s,g) = (M_g + q_g (a - 1)) / (norm(bold(v)_g)_(q_g)^(q_g) + q_g b),
$

and for complex data

$
tau_n = (N + a - 1) / (norm(r)_2^2 + b), quad
tau_(s,g) = (2M_g slash q_g + a - 1) / (norm(bold(v)_g)_(q_g)^(q_g) + b).
$

The shape parameters $q_g$ are obtained by a one-dimensional minimization of the negative log-posterior on the interval `shape_bounds` (by default $[0.05, 2]$). In the real case, the objective is:

$ M_g log Gamma(1/q_g) - M_g/q_g log(tau_s / q_g) - (M_g + a - 1) log q_g + b q_g + tau_s / q_g sum_i |v_i|^q_g. $

Estimating $q_g$ lets the data decide between a sparse and a distributed reconstruction, which makes the method fully automatic. The weakly informative hyperpriors use $a = 1$ and a small $b$.

== Estimated or fixed hyperparameters

Each hyperparameter is either estimated (`Estimated()`) or fixed:

```julia
#| eval: false
Bayesian(prior)                                     # τs, q estimated; τn = 1 if R is given, estimated otherwise
Bayesian(prior; τn = Estimated())                   # R known up to a scale factor
Bayesian(Groups(...); τs = [τ₁, τ₂], q = Fixed())   # τs fixed per group, q from the prior
Bayesian(Lq(2.0); τn = 1.0, τs = 0.5, q = Fixed())  # all fixed: exact Gaussian posterior
```

With `R` the exact noise covariance, $tau_n = 1$; when only the relative variances are known, $tau_n$ is estimated as a global scale factor.

= Relevance vector regression

The relevance vector regression assigns *one Gaussian prior precision per component* of $bold(v) = bold(L u)$, in the spirit of sparse Bayesian learning and the relevance vector machine @Tipping2001. This automatic relevance determination (ARD) prior is selected by `solve(prob, Bayesian(ARD()))`, or `Bayesian(ARD(L = D))` with a smoothing operator:

$
p(v_i | tau_i) prop exp(-phi tau_i |v_i|^2), quad tau_i tilde cal(G)(tau_i|a, b),
$

with $phi = 1 slash 2$ for real data and $phi = 1$ for complex data. The MAP alternates:

$
tau_i = (k slash 2 + a - 1) / (phi |v_i|^2 + b), quad
bold(u) = (bold(H)^sf(H) bold(H) + bold(L)^sf(H) bold(Lambda) bold(L))^(-1) bold(H)^sf(H) bold(y), quad bold(Lambda) = bold(tau) / tau_n,
$

(and the update of $tau_n$ if estimated), where $k = 1$ for real and $k = 2$ for complex data and $bold(tau)$ is the vector of prior precisions. The precisions of the irrelevant components grow without bound, which drives them to zero: the prior is Gaussian component-wise, but the resulting estimate is sparse. The algorithm is initialized with $lambda = norm(2 bold(H)^sf(H) bold(y))_infinity$ @Kim2007.

#bibliography("/refs.bib", title: [References], style: "ieee")
