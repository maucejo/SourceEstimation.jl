#import "/.calepin/calepin.typ" as calepin
#import "/_lib/ui.typ": *
#show: math-html

#set document(title: [Linear inverse problems])
#metadata((description: "Forward models of source identification problems and why their inversion is ill-posed.")) <website-metadata>

#set math.equation(numbering: n => numbering("(1)", n), supplement: "Eq.")

#title()

This page introduces the class of problems addressed by `SourceEstimation.jl` and explains why a naive inversion fails. The next pages describe the #link("data-preparation.html")[construction of the forward model from impulse responses or state-space models], the #link("regularization.html")[regularization strategies], their #link("bayesian.html")[Bayesian interpretation], the #link("algorithms.html")[algorithms] and the #link("uncertainty.html")[posterior uncertainty].

= Real or complex data

Depending on the problem, the data and the unknowns are *real* (time domain, static or real modal problems) or *complex* (frequency domain). `SourceEstimation.jl` handles both with the same code: the field is deduced from the element types of `H` and `y` (`Float64` or `ComplexF64`), and the formulas that depend on it, essentially the probability distributions of the #link("bayesian.html")[Bayesian model], are selected by dispatch. All the pages of this section use the following conventions, valid in both cases.

#table(
  columns: (auto, 1fr, 1fr),
  align: left,
  table.header([*Notation*], [*Real data*], [*Complex data*]),
  [$bb(K)$], [$bb(R)$], [$bb(C)$],
  [$bold(x)^*$], [$bold(x)$], [complex conjugate],
  [$bold(A)^sf(H)$], [transpose $bold(A)^top$], [conjugate transpose $(bold(A)^*)^top$],
  [$|x|$], [absolute value], [modulus],
  [$norm(bold(x))_2^2 = bold(x)^sf(H) bold(x)$], [$sum_i x_i^2$], [$sum_i |x_i|^2$],
  [$(partial f) / (partial x^*)$], [$1/2 (partial f) / (partial x)$], [Wirtinger derivative $1/2 ((partial f) / (partial a) + i (partial f) / (partial b))$, with $x = a + i b$],
  [$cal(N)(bold(mu), bold(Sigma))$], [real Gaussian], [circular complex Gaussian],
)

With these conventions, the normal equations, the IR weights and the posterior precision have the same expression for real and complex data; only the constants of the Bayesian model differ.

= Forward models

Source identification consists in recovering the excitation $bold(u) in bb(K)^(n_u)$ of a system from measurements $bold(y) in bb(K)^(n_y)$ of its response. For a linear system, the measurements are related to the sources by a linear forward operator $bold(H) in bb(K)^(n_y times n_u)$:

$ bold(y) = bold(H) space.hair bold(u) + bold(n), $ <eq-model>

where $bold(n) in bb(K)^(n_y)$ is the measurement noise, whose model is given with the #link("regularization.html#data-fidelity-term")[data fidelity term]. The structure of $bold(H)$ depends on the domain.

== Frequency domain

At a angular frequency $omega$, the $n_y$ measured responses and the $n_u$ unknown forces are related by the matrix of frequency response functions (FRFs) $bold(H)(omega) in bb(C)^(n_y times n_u)$, obtained experimentally or from a numerical model. For a modal model:

$ H_(i j)(omega) = sum_n (phi_n (x_i) phi_n (x_j)) / (omega_n^2 - omega^2 + 2 i xi_n omega_n omega). $

Over a frequency band $omega_1, dots, omega_(n_f)$, the unknowns form the matrix $bold(U) = [bold(u)(omega_1), dots, bold(u)(omega_(n_f))] in bb(C)^(n_u times n_f)$ and the forward operator is block-diagonal, that is:

$ "vec"(bold(Y)) = "diag"(bold(H)(omega_1), dots, bold(H)(omega_(n_f))) "vec"(bold(U)) + "vec"(bold(N)). $

Each frequency can be solved independently, unless the prior couples them (see #link("regularization.html#mixed-norms")[mixed norms]) @Aucejo2018b.

== Time domain

In the time domain, the response is the convolution of the forces with the impulse responses $bold(h)_(i j)(t)$. With a sampling period $Delta t$, the discretized convolution reads:

$ bold(y)(t_k) = sum_(l=1)^k bold(h)(t_k - t_l) space.thin bold(u)(t_l) Delta t, $

which defines a block lower-triangular Toeplitz matrix $bold(H) in bb(R)^(n_y n_t times n_u n_t)$ acting on $"vec"(bold(U))$, $bold(U) in bb(R)^(n_u times n_t)$ @Aucejo2019b. This matrix is built by `convolution_matrix`, from sampled impulse responses or from a discrete-time state-space model (see #link("data-preparation.html")[data preparation]).

== A common layout

In both domains, the unknown is a matrix $bold(U) in bb(K)^(n_u times n_s)$ whose *rows* are the reconstruction points (space) and whose *columns* are the samples (frequencies or time steps); a single-frequency problem has $n_s = 1$. Global vectors are stacked sample by sample, $bold(u) = "vec"(bold(U))$, i.e. $u_(i + (j-1) n_u) = U_(i j)$. This convention gives the same meaning to groups, smoothing operators and mixed norms in all domains.

= Ill-posedness

== Singular value decomposition

Let $bold(H) = sum_i sigma_i bold(v)_i bold(w)_i^H$ be the singular value decomposition of $bold(H)$ (real or complex singular vectors $bold(v)_i$, $bold(w)_i$, real singular values), with $sigma_1 >= sigma_2 >= dots >= sigma_r > 0$. The least-squares solution of @eq-model is:

$ hat(bold(u))_"LS" = sum_(i=1)^r (bold(v)_i^H bold(y)) / sigma_i bold(w)_i = bold(u) + sum_(i=1)^r (bold(v)_i^H bold(n)) / sigma_i bold(w)_i. $ <eq-ls>

Source identification problems are *discrete ill-posed problems* @Hansen2010: the singular values decay gradually towards zero, so that the condition number $sigma_1 slash sigma_r$ is very large. The noise components $bold(v)_i^H bold(n)$ do not decay, and the second sum of @eq-ls dominates the solution: the least-squares estimate is useless, even with a very low noise level.

== The discrete Picard condition

A meaningful solution can only be recovered if the Fourier coefficients of the exact data $|bold(v)_i^H bold(H u)|$ decay faster than the singular values. This condition is known as the discrete Picard condition. Above the noise level, the coefficients $|bold(v)_i^H bold(y)|$ level off and the corresponding components must be filtered out. This is the role of *regularization* to replace @eq-ls by a filtered expansion:

$ hat(bold(u)) = sum_(i=1)^r f_i (bold(v)_i^H bold(y)) / sigma_i bold(w)_i, $

where the filter factors $f_i in [0, 1]$ damp the components dominated by noise. The Tikhonov regularization, for instance, uses $f_i = sigma_i^2 slash (sigma_i^2 + lambda)$ where $lambda$ is the regularization parameter.

== Assessing the ill-posedness

`ill_posedness(prob; R)` quantifies these properties for a given problem, independently of the regularization. It computes the SVD of the operator (#link("regularization.html#data-fidelity-term")[whitened] by $bold(R)$, as in `solve`; one analysis per frequency for a space–frequency problem, a single one of size $n_y n_t times n_u n_t$ for a space–time problem) and the coefficients $beta_i = |bold(v)_i^H bold(y)|$, then returns:

- the *noise level* $eta$ of the coefficients. When the noise covariance is known, the whitened noise has unit variance and $bb(E)[abs(bold(v)_i^H bold(n))^2] = 1$ for real and circular complex noise, so $eta = 1$. Otherwise, $eta$ is estimated from the part of the data outside the range of $bold(H)$ when $n_y > r$, $eta^2 = (norm(bold(y))_2^2 - sum_(i <= r) beta_i^2) slash (n_y - r),$ or else from the last quarter of the coefficients, assumed dominated by the noise;

- the *Picard index* $k$, corresponding to the number of leading components that emerge from the noise. Since the coefficients are noisy, they are first smoothed by a moving geometric mean over $2q + 1$ components (`window`, 5 by default), $macron(beta)_i = (product_(j = i - q)^(i + q) beta_j)^(1 slash (2q + 1))$, and $k$ is the last index such that $macron(beta)_i > tau eta$ (`τ = 2` by default). These $k$ components can be recovered by a regularization; the other ones must be filtered out;

- the *Picard slope* $b$, obtained by the least-squares fit $log macron(beta)_i approx a + b log sigma_i$ over the $k$ first components. The coefficients decay as $sigma_i^b$, so that the coefficients of the solution $|bold(w)_i^H hat(bold(u))_"LS"| = beta_i slash sigma_i$ decay as $sigma_i^(b-1)$: the discrete Picard condition holds for $b > 1$;

- the *condition number* $sigma_1 slash sigma_"min"$, the *numerical rank* $r$ (singular values above $epsilon space.hair sigma_1 max(n_y, n_u)$, $epsilon$ being the machine precision) and the *nullity* $n_u - r$, i.e. the dimension of the null space: components of the sources that have no effect on the data at all (for instance beyond the number of modes of a modal model), or in an underdetermined problem;

- the *decay* of the singular values: degree $alpha$ of the polynomial fit $sigma_i approx sigma_1 i^(-alpha)$, and the classification of the problem as mildly ($alpha <= 1$), moderately ($alpha > 1$) or severely ill-posed, when an exponential decay $sigma_i approx sigma_1 e^(-mu i)$ fits better.

The fields `σ`, `β` and `βm` (smoothed coefficients $macron(beta)_i$) of the result give the *Picard plot* of the problem: $sigma_i$, $beta_i$ and $macron(beta)_i slash sigma_i$ against $i$, on a logarithmic scale, drawn by `picardplot` (Makie extension).

#calepin.elements.callout(kind: "note")[
The Picard condition is a smoothness condition *with respect to the singular vectors* of $bold(H)$, not to the space. In structural dynamics, at a given frequency, the leading singular vectors are associated with the modes close to that frequency, which are the most amplified, and not with the modes of longest wavelength.

A field that looks smooth, but projects onto modes far from the excitation frequency, may thus violate the condition, while a point force, which excites all the modes, gives coefficients $beta_i$ roughly proportional to $sigma_i$ ($b approx 1$): its expansion on the singular vectors hardly decays, so that it cannot be represented by a few of them, which is why the Tikhonov regularization spreads it (see the #link("../tutorials/point-force.html")[point force tutorial]).
]

#bibliography("/refs.bib", title: [References], style: "ieee")
