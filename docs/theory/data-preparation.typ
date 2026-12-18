#import "/.calepin/calepin.typ" as calepin
#import "/_lib/ui.typ": *
#show: math-html

#set document(title: [Data preparation])
#metadata((description: "Convolution matrices of space–time problems from impulse responses or state-space models, and noise variance at a given signal-to-noise ratio.")) <website-metadata>

#set math.equation(numbering: n => numbering("(1)", n), supplement: "Eq.")

#title()

`solve` takes a forward operator $bold(H)$, data $bold(y)$ and, optionally, a noise covariance $bold(R)$ (see the #link("inverse-problems.html#forward-models")[forward models] and the #link("regularization.html#data-fidelity-term")[data fidelity term]). In the frequency domain, $bold(H)$ is directly the matrix of the FRFs, one per frequency. In the time domain, the convolution must be assembled into a matrix acting on all the time steps; this page describes how `convolution_matrix` builds it from impulse responses or from a discrete-time state-space model, and how `noise_variance` gives the covariance $bold(R)$ of a noise added at a prescribed signal-to-noise ratio.

#figure(
  table(
    columns: (auto, auto, 1fr),
    align: left,
    table.header([*Input*], [*Call*], [*Blocks of $bold(H)$*]),
    [impulse responses], [`convolution_matrix(h, Δt)`], [$bold(h)(t_(m+1)) Delta t$],
    [state-space model], [`convolution_matrix(A, B, C, D, nt)`], [$bold(D)$, then $bold(C A)^(m-1) bold(B)$],
    [input at two time steps], [`convolution_matrix(A, (Bp, Bm), C, D, nt)`], [$bold(D) + bold(C B)_p$, then $bold(C A)^(m-1) (bold(A B)_p + bold(B)_m)$],
    [StructuralVibration.jl model], [`convolution_matrix(dss, C, D, nt)`], [as above, with $bold(B)_p$ = `Bdp`, $bold(B)_m$ = `Bd`],
  ),
  caption: [Construction of the convolution matrix of a space–time problem. $m >= 1$ is the lag, in time steps, of the block subdiagonal; `D` may be omitted when it is zero.],
)

= Structure of the convolution matrix

In the time domain, the unknown is the matrix $bold(U) = [bold(u)_1, dots, bold(u)_(n_t)] in bb(R)^(n_u times n_t)$ of the sources at the time steps $t_1, dots, t_(n_t)$, and the data form the matrix $bold(Y) = [bold(y)_1, dots, bold(y)_(n_t)] in bb(R)^(n_y times n_t)$, following the #link("inverse-problems.html#a-common-layout")[common layout]. For a causal, linear and time-invariant system with zero initial conditions, the response at $t_k$ only depends on the sources at the previous time steps and on the lag between them:

$ bold(y)_k = sum_(l=1)^k bold(H)_(k-l) space.thin bold(u)_l, $ <eq-discrete-conv>

where the blocks $bold(H)_m in bb(R)^(n_y times n_u)$ are the discrete impulse responses of the system. Stacking the time steps, $"vec"(bold(Y)) = bold(H) "vec"(bold(U))$, with the block lower-triangular Toeplitz matrix:

$ bold(H) = mat(
  bold(H)_0, bold(0), dots.c, bold(0);
  bold(H)_1, bold(H)_0, dots.down, dots.v;
  dots.v, dots.down, dots.down, bold(0);
  bold(H)_(n_t - 1), dots.c, bold(H)_1, bold(H)_0;
) in bb(R)^(n_y n_t times n_u n_t). $ <eq-toeplitz>

The upper blocks vanish by causality, and each block diagonal is constant by time invariance. `InverseProblem(H, Y)` recognizes a space–time problem when `Y` is a matrix and `size(H, 1) == length(Y)`: the reconstructed field `sol.u` is then an $n_u times n_t$ matrix.

The matrix is dense and its size grows with the square of the number of time steps: $n_t = 150$ steps, 12 sensors and 9 reconstruction points already give a $1800 times 1350$ matrix (see the #link("../tutorials/time-domain.html")[time-domain tutorial]). The two ways of computing the blocks $bold(H)_m$ are detailed below.

#calepin.elements.callout(kind: "note")[
When the diagonal block $bold(H)_0$ vanishes, i.e. when the source at $t_k$ has no instantaneous effect on the measurement at $t_k$ (displacements or velocities computed from a model without feedthrough), the sources at the last time step $t_(n_t)$ have no effect on the data at all: the last $n_u$ columns of $bold(H)$ are zero, and these unknowns belong to the null space of the operator. They cannot be identified and are set by the regularization alone; more generally, the last time steps of a reconstruction are always poorly determined, since few measurements depend on them.
]

= From impulse responses

The response of the system to the sources is the convolution (Duhamel) integral

$ bold(y)(t) = integral_0^t bold(h)(t - tau) space.thin bold(u)(tau) dif tau, $

where $h_(i j)(t)$ is the response of sensor $i$ to a unit impulse at point $j$. Sampling at $t_k = (k - 1) Delta t$ and approximating the integral by the rectangle rule gives @eq-discrete-conv with:

$ bold(H)_m = bold(h)(t_(m+1)) space.thin Delta t = bold(h)(m Delta t) space.thin Delta t, quad m = 0, dots, n_t - 1. $ <eq-blocks-h>

`convolution_matrix(h, Δt)` takes the sampled impulse responses as an $n_y times n_u times n_t$ array, `h[i, j, k]` $= h_(i j)(t_k)$, whose first sample corresponds to $t = 0$ (a vector of length $n_t$ for a single input and a single output). The impulse responses can be measured, computed by a finite element model, or obtained by modal synthesis. For a modal model with mass-normalized mode shapes $phi_n$, natural angular frequencies $omega_n$ and damping ratios $xi_n$:

$ h_(i j)(t) = sum_n phi_n (x_i) phi_n (x_j) h_n (t), quad h_n (t) = e^(-xi_n omega_n t) (sin(omega_(d,n) t)) / omega_(d,n), quad omega_(d,n) = omega_n sqrt(1 - xi_n^2), $

where $h_n$ is the displacement impulse response of the $n$-th mode, with a unit modal mass (`impulse_response` of a `Sdof` in StructuralVibration.jl). With the mode shapes at the sensors `ϕm` and at the reconstruction points `ϕr`, and `hmodes` the vector of the sampled $h_n$:

```julia
#| eval: false
h = stack(ϕm * Diagonal([hn[k] for hn in hmodes]) * transpose(ϕr) for k in eachindex(t)) # ny × nu × nt
H = convolution_matrix(h, step(t))
```

The rectangle rule assumes that the impulse responses vary little over a time step: the sampling frequency must be well above the highest natural frequency of the model (the time-domain tutorial keeps the modes below $f_s slash 2.5$).

= From a state-space model

== Standard form

A discrete-time state-space model of the system reads:

$
cases(
  bold(z)_(k+1) &= bold(A z)_k + bold(B u)_k,
  bold(y)_k &= bold(C z)_k + bold(D u)_k,
)
$ <eq-ss>

where $bold(z)_k in bb(R)^n$ is the state vector, $bold(A)$ the state matrix, $bold(B)$ the input matrix, $bold(C)$ the output (observation) matrix and $bold(D)$ the feedthrough matrix. It is obtained by discretizing a continuous-time model over the time step $Delta t$, under an assumption on the variation of the input over the step (zero-order hold, ZOH: constant input). The time steps $t_1, dots, t_(n_t)$ follow an initial time $t_0$ at which the state and the input vanish, $bold(x)_0 = bold(0)$ and $bold(u)_0 = bold(0)$, so that $bold(x)_1 = bold(0)$. Unrolling the recurrence @eq-ss from this state gives:

$ bold(z)_k = sum_(l=1)^(k-1) bold(A)^(k-l-1) bold(B u)_l, quad bold(y)_k = sum_(l=1)^(k-1) bold(C A)^(k-l-1) bold(B u)_l + bold(D u)_k, $

that is @eq-discrete-conv with the *Markov parameters* of the model as blocks:

$ bold(H)_0 = bold(D), quad bold(H)_m = bold(C A)^(m-1) bold(B), quad m >= 1. $ <eq-markov>

`convolution_matrix(A, B, C, D, nt)` computes them by the recurrence $bold(A)^m bold(B) = bold(A) (bold(A)^(m-1) bold(B))$, and `convolution_matrix(A, B, C, nt)` takes $bold(D) = bold(0)$. Unlike @eq-blocks-h, the blocks are not multiplied by $Delta t$: the integration over the time step is already contained in the discrete matrices $bold(A)$ and $bold(B)$.

== Input at two consecutive time steps

A first-order hold (FOH: input varying linearly over each time step) or a time integration scheme of the Newmark family (Newmark, HHT, generalized-α, #sym.dots) gives a model in which the input enters at two consecutive time steps:

$ bold(z)_(k+1) = bold(A z)_k + bold(B)_p bold(u)_(k+1) + bold(B)_m bold(u)_k, quad bold(y)_k = bold(C z)_k + bold(D u)_k. $ <eq-ss2>

It reduces to the standard form with the change of variable $macron(bold(z))_k = bold(z)_k - bold(B)_p bold(u)_k$:

$ macron(bold(z))_(k+1) = bold(A) macron(bold(z))_k + (bold(A B)_p + bold(B)_m) bold(u)_k, quad bold(y)_k = bold(C macron(bold(z)))_k + (bold(D) + bold(C B)_p) bold(u)_k, $

with $macron(bold(z))_0 = bold(z)_0 - bold(B)_p bold(u)_0 = bold(0)$. The Markov parameters @eq-markov of this model give the blocks

$ bold(H)_0 = bold(D) + bold(C B)_p, quad bold(H)_m = bold(C A)^(m-1) (bold(A B)_p + bold(B)_m), quad m >= 1. $

`convolution_matrix(A, (Bp, Bm), C, D, nt)` builds them, the tuple `(Bp, Bm)` taking the place of `B`. Without feedthrough ($bold(D) = bold(0)$), this is the reconstruction model of the space–time regularization described in Ref.~@Aucejo2019b, derived there for the generalized-α method (Eqs. (17)–(20), where $bold(B)_p$, $bold(B)_m$ and $bold(C)$ are denoted $bold(B)^+$, $bold(B)^-$ and $bold(O)$). A standard model is the special case $bold(B)_p = bold(0)$, $bold(B)_m = bold(B)$.

== Non-zero initial conditions

When the system is not at rest at $t_0$, the data also contain the free response of the model, which does not depend on the unknowns. Unrolling @eq-ss2 from $bold(x)_0$ and $bold(u)_0$:

$ bold(y)_k = bold(y)_k^0 + sum_(l=1)^k bold(H)_(k-l) space.thin bold(u)_l, quad bold(y)_k^0 = bold(C A)^k bold(x)_0 + bold(C A)^(k-1) bold(B)_m bold(u)_0, $

($bold(B)_m = bold(B)$ for a standard model). The initial conditions being known, the free response is subtracted from the measurements, and the problem $"vec"(bold(Y) - bold(Y)^0) = bold(H) "vec"(bold(U))$ is solved with the same matrix $bold(H)$ @Aucejo2019b.

== Models of StructuralVibration.jl

#link("https://maucejo.github.io/StructuralVibration.jl/")[StructuralVibration.jl] builds discrete-time models `DiscreteStateSpace` with `c2d` (methods `ZOH()`, `FOH()`, `BLH()`, `RK4()`, from a continuous model `ss_model(K, M, C)` or `ss_modal_model(ωn, ξn, ϕn)`), or directly with a Newmark-family scheme (`ss_model(K, M, C, h, alg)`). Their state equation $bold(z)_(k+1) = bold(A)_d bold(z)_k + bold(B)_d bold(u)_k + bold(B)_(d p) bold(u)_(k+1)$ is @eq-ss2 with $bold(A) = bold(A)_d$, $bold(B)_p = bold(B)_(d p)$ and $bold(B)_m = bold(B)_d$ ($bold(B)_(d p) = bold(0)$ for ZOH and BLH). When `StructuralVibration.jl` is loaded, the package extension accepts them directly:

```julia
#| eval: false
using StructuralVibration
dss = c2d(ss_model(K, M, Cv), Δt, FOH())         # state z = [x; ẋ], Cv: damping matrix
H = convolution_matrix(dss, [I zeros(n, n)], nt) # observation of the n displacements
```

The observation matrix $bold(C)$ and the feedthrough $bold(D)$ select the measured quantities. For the state $bold(z) = [bold(x); dot(bold(x))]$ of `c2d`, displacements and velocities are rows of $bold(C)$, while accelerations, $dot.double(bold(x)) = bold(M)^(-1) (bold(u) - bold(K x) - bold(C)_v dot(bold(x)))$, need a feedthrough: $bold(C) = [-bold(M)^(-1) bold(K), -bold(M)^(-1) bold(C)_v]$ and $bold(D) = bold(M)^(-1)$, restricted to the measured degrees of freedom. The state $bold(z) = [bold(x); dot(bold(x)); dot.double(bold(x))]$ of the Newmark-family schemes contains the accelerations. The state-space time solver of `StructuralVibration.jl` (`StateSpaceTimeProblem`) stores the initial time $t_0$ in the first column of the force and response matrices: data simulated from rest must have a zero first column of forces, and the measurements are the columns `2:end` of the response.

= Noise variance

Synthetic data are obtained by adding to the noise-free response $bold(Y)_0$ a white Gaussian noise of prescribed signal-to-noise ratio, defined for each measurement point $i$ as the ratio of the mean power of its signal to the variance of the noise:

$ "SNR"_"dB" = 10 log_10 (P_i / sigma_i^2), quad P_i = 1/n_s sum_(k=1)^(n_s) abs(Y_(0, i k))^2, $

where $n_s$ is the number of samples (time steps or frequencies). `noise_variance(Y0, snr_dB)` returns the variances:

$ sigma_i^2 = P_i / 10^("SNR"_"dB" slash 10), $

one per measurement point (row of `Y0`), with the convention of `agwn` in `StructuralVibration.jl`; for a vector `y0`, a single variance computed on all its entries. Since every measurement point receives the same signal-to-noise ratio, the variances differ from point to point: the vector of the $n_y$ variances is passed as is to the keyword `R` of `solve`, which reads it as one variance per measurement point, common to all the samples (see the #link("regularization.html#data-fidelity-term")[data fidelity term]):

```julia
#| eval: false
Y = agwn(Y0, 25)                                   # StructuralVibration.jl
sol = solve(InverseProblem(H, Y), formulation; R = noise_variance(Y0, 25))
sol = solve(InverseProblem(H, y), formulation; R = noise_variance(y0, 25) * I) # vector data
```

`noise_variance` requires the noise-free signal and is therefore meant for numerical validations. On measured data, the noise covariance is estimated from measurements without excitation; when it is only known up to a scale factor, the #link("bayesian.html")[Bayesian formulation] estimates this factor with `τn = Estimated()`.

#calepin.elements.callout(kind: "note")[
When `StructuralVibration.jl` is loaded, two of its functions complement `noise_variance`:

- `agwn(Y0, snr_dB)` adds to the noise-free signal the noise whose variance is given by `noise_variance(Y0, snr_dB)`;
- `varest(Y)` estimates the noise variance from the noisy signal alone, which is useful when $bold(Y)_0$ is unknown, e.g. for measured data. It returns one variance per row of `Y`, in the form expected by the keyword `R`:

```julia
#| eval: false
using StructuralVibration: agwn, varest
sol = solve(InverseProblem(H, Y), formulation; R = varest(Y))
```

`varest` assumes that the noise-free signal varies *smoothly* from one sample to the next, and attributes the rest to the noise. The time or frequency step must therefore be fine enough: when sharp resonances are described by a few frequency lines only, a part of the signal is mistaken for noise and the variance is overestimated. `varest(Y, DerricoEst())` is then generally less sensitive to the sampling. For the same reason, `varest` does not apply to single-frequency data, whose entries are measurement points rather than successive samples.
]

#bibliography("/refs.bib", title: [References], style: "ieee")
