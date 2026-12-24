#import "/.calepin/calepin.typ" as calepin
#import "/_lib/ui.typ": *
#show: math-html

#set document(title: [Visualizing solutions and algorithms])
#metadata((description: "Plots of the solutions and diagnostic plots: choice of the regularization parameter, filter factors, convergence of the iterations and of the Markov chains.")) <website-metadata>

#calepin.setup(fig-width: 100%)

```julia
#| echo: false
#| results: "hide"
#| message: false
#| warning: false
include(isfile("_lib/setup.jl") ? "_lib/setup.jl" : "../_lib/setup.jl")
```

#title()

A reconstruction can fail for several reasons: the regularization parameter is badly chosen, the prior does not fit the sources, the iterations have not converged, or the data simply do not contain the information. This tutorial presents the plots of the package that tell these situations apart, on the point force of the #link("point-force.html")[first tutorial].

#badges(
  badge[Makie],
  badge(color: julia.red)[Choice of λ],
  badge(color: julia.green)[Convergence],
  badge(color: julia.purple)[Solutions],
)

#tutorial-info(
  learn: [how to display a solution, whatever its nature, and how to read the diagnostic plots: L-curve, criteria of the parameter choice rules, filter factors, iterations and Markov chains.],
  prerequisites: [the tutorial on the #link("point-force.html")[localization of a point force].],
  duration: [about 20 minutes.],
)

The functions are provided by the Makie extension of the package, available as soon as a backend is loaded (`using CairoMakie` for static figures, `using GLMakie` for interactive windows). They follow the active Makie theme. Each of them returns a `Figure`, whose attributes are set by the keywords `figure` and `axis`; the functions made of a single panel have a variant with `!` that draws in an existing `Axis`.

#table(
  columns: (auto, 1fr),
  align: left,
  table.header([*Function*], [*Question*]),
  [`picardplot`], [Do the data contain the information sought? (see the #link("point-force.html#how-ill-posed-is-the-problem")[first tutorial])],
  [`lcurveplot`, `criterionplot`], [Is the regularization parameter well chosen, and is it well determined?],
  [`priorplot`], [Which prior is actually applied to each component?],
  [`filterplot`], [Which part of the data does the solution use?],
  [`convergenceplot`], [Have the iterations converged, and how do the parameters evolve?],
  [`chainplot`], [Do the Markov chains sample the posterior distribution?],
  [`solutionplot`], [What does the solution look like, with which uncertainty?],
)

```julia
import StructuralVibration as SV
using StructuralVibration: Beam, ModalFRFProblem, modefreq, modeshape, agwn

Random.seed!(1)
beam = Beam(1.0, 3e-4, 2.5e-9, 2.1e11, 7850.)
ωn, kn = modefreq(beam, 5000.)
grid(n) = collect(range(0, 1, length = n + 2)[2:end-1])
xm, xu = grid(40), grid(31)                 # sensors, reconstruction points
ϕm, ϕu = modeshape(beam, kn, xm), modeshape(beam, kn, xu)
f0 = (ωn[5] + ωn[6]) / 4π
H = SV.solve(ModalFRFProblem(ωn, 0.01, f0, ϕm, ϕu); quantity = SV.Acceleration(), progress = false).u[:, :, 1]

uref = zeros(ComplexF64, 31); uref[9] = 1   # unit point force
y = agwn(H * uref, 26)
R = noise_variance(H * uref, 26) * I        # noise covariance
prob = InverseProblem(H, y)
```

= The weights and the prior

The solutions below are a Tikhonov solution and a sparse one:

```julia
tikhonov = solve(prob, Additive(Lq(2.0); λ = GCV()); R, precision = true)
sparse = solve(prob, Multiplicative(Lq(0.5)); R)
sparse.weights
```

A non-quadratic problem is solved as a sequence of weighted quadratic problems, and its solution is that of the last one, $min_(bold(u)) norm(bold(y) - bold(H space.hair u))_2^2 + lambda norm(bold(W)^(1 slash 2) bold(L space.hair u))_2^2$. The field `weights` of the solution gives the weights $bold(W)$ (`weights.W`), the parameter $lambda$ of each group (`weights.λ`) and their product $bold(D) = lambda bold(W)$ (`weights.D`). For the MAP estimate of real data, `weights.λ` is $2 tau_s slash (q tau_n)$, whereas `sol.λ` is $tau_s slash tau_n$: use `weights.D` rather than the product of `sol.λ` and `weights.W`. `solutionplot`, presented at the end of this page, accepts any array:

```julia
#| fig-alt-text: "Weights of the last iteration on a logarithmic scale: very small at the position of the force, very large elsewhere."
solutionplot(sparse.weights.W; coords = xu, quantity = "W", axis = (; yscale = log10, xlabel = "Position x (m)"))
```

The weight is minimal at the position of the force, which is hardly penalized, and more than two orders of magnitude larger elsewhere. This is how a sparse prior localizes a source.

In the Bayesian point of view, each component has an equivalent Gaussian prior at the solution, of variance $1 slash (tau_n D_i)$. `priorplot` compares it with the generalized Gaussian prior of the formulation, $p(v) prop exp(-phi.alt tau_s |v|^q)$:

```julia
#| fig-alt-text: "Left: density of the prior and equivalent Gaussian densities of the component of the force and of another one. Right: equivalent standard deviation and modulus of each component."
bayes = solve(prob, Bayesian(Lq(1.0)); trace = true)
priorplot(bayes)
```

On these logarithmic scales, a Gaussian law is a plateau that falls beyond its standard deviation. All the components share the same prior, with a peak at zero and heavy tails, but their equivalent Gaussian laws are very different: at the position of the force, the standard deviation is about 0.6 and the law leaves the component free to reach its value (dotted line); everywhere else, it is 100 times smaller and attracts the components to zero. The curve on the right shows it for all the components. For an `ARD` prior, which has one precision per component, only the equivalent Gaussian laws are drawn. `prior_analysis` returns the values of the figure, and `prior_precision` the precision matrix $tau_n bold(L)^H bold(D) bold(L)$ of the equivalent Gaussian prior of $bold(u)$.

= Choosing the regularization parameter

`lcurveplot` draws the norm of the solution against the residual for all the values of $lambda$, and places the parameters selected by the rules. Without solution, the analysis is that of the Tikhonov regularization:

```julia
#| fig-alt-text: "L-curve of the Tikhonov regularization with the parameters selected by six rules: five near the corner, the U-curve far on the right."
rules = (LCurve(), GCV(), Discrepancy(), UPRE(), UCurve(), Reginska())
lcurveplot(prob; rules, R)
```

On the vertical part of the curve, on the left, the regularization is too weak: the norm of the solution increases without any benefit for the residual. On the right, it is too strong: the solution no longer explains the data. All the rules select a parameter near the corner, except the U-curve, which clearly over-regularizes. `criterionplot` shows why, with the criterion of each rule:

```julia
#| fig-alt-text: "Criterion of each of the six rules as a function of lambda, with the selected parameter."
criterionplot(prob; rules, R)
```

Three features are worth looking at:

- the *sharpness* of the optimum. The curvature of the L-curve has a clear maximum, while the minima of GCV and UPRE are very flat on their left side: a small change of the data can shift the parameter by a decade or more;
- the *position* of the optimum. The minimum of the U-curve lies at large $lambda$, where the residual is far above the noise level (the dashed target of the panel `Discrepancy`);
- the *absence* of optimum, reported in the subtitle. For instance, the discrepancy principle has no solution when the noise variance is strongly underestimated, here by a factor of 10: the residual remains above the target, however small the parameter.

```julia
#| fig-alt-text: "Discrepancy principle with an underestimated noise variance: the residual never reaches the target."
criterionplot(prob; rules = Discrepancy(), R = R / 10)
```

A moderate error is more insidious. With `R / 2`, the target is only reached by fitting the noise with the numerically zero singular values: the rule returns a parameter of the order of $10^(-27)$, and the same plot reveals it at once.

#calepin.elements.callout(kind: "note")[
`solve` searches for the parameter between the squares of the smallest and of the largest (generalized) singular values. The subtitle mentions `search bound` when the parameter selected is one of these bounds: the optimum of the criterion may then lie outside. This happens for well-conditioned problems with little noise, which hardly need any regularization.
]

For a non-quadratic term, the criteria depend on the weights, hence on the solution. Given a solution of the problem, the same functions analyze the weighted problem of the last iteration; the circle, or the dotted line, is the parameter of the solution:

```julia
#| fig-alt-text: "Criteria of GCV, the L-curve and UPRE for the weighted problem of the last iteration of the l0.5 solution, with its parameter."
criterionplot(prob, sparse; rules = (GCV(), LCurve(), UPRE()), R)
```

The parameter of the multiplicative formulation, updated at each iteration without any rule, can thus be compared with those that the rules would select for the same weights. It is about ten times smaller here, in the region where the GCV functional is still flat: the solution hardly depends on this difference, the weights having already localized the force. The curves are also available as numbers with `parameter_analysis`:

```julia
pa = parameter_analysis(prob, sparse; rules = (GCV(), LCurve(), UPRE()), R)
[(r.name, round(r.λ; sigdigits = 3)) for r in pa.rules], round(pa.solution.λ; sigdigits = 3)
```

= What the regularization keeps from the data

The solution can be written as a filtered expansion on the (generalized) singular vectors. The *filter factors* $f_i = gamma_i^2 slash (gamma_i^2 + lambda)$ tell which components of the data are kept ($f_i approx 1$) or discarded ($f_i approx 0$), and their sum is the *effective number of parameters* of the solution.

```julia
#| fig-alt-text: "Filter factors of the Tikhonov and l0.5 solutions, decreasing from one to zero, with their effective numbers of parameters."
fig = Figure(size = (840, 340))
ax = Axis(fig[1, 1], xlabel = "Component i", ylabel = "Filter factor")
filterplot!(ax, prob, tikhonov; R, label = "Tikhonov")
filterplot!(ax, prob, sparse; R, label = "Multiplicative ℓ0.5")
Legend(fig[1, 2], ax)
fig
```

The 31 unknowns are not estimated independently: the solutions use about ten combinations of the data. Beyond the 14th component, the factors are zero whatever the regularization, since the rank of $bold(H)$ is the number of modes. The components of the two solutions are not the same, though: those of the sparse one are the generalized singular vectors of $(bold(H), bold(W)^(1 slash 2))$, which are concentrated around the force. With a similar number of parameters, the weights make the difference.

= Convergence of the iterations

By default, `solve` only keeps the stopping criterion of each iteration. With `trace = true`, as for the solution `bayes` above, it also records the residual, the regularization terms and the parameters in `sol.trace`; the solution is the same. `convergenceplot` draws all the quantities available. For the Bayesian formulation, the precisions and the shape of the prior are estimated along the iterations:

```julia
#| fig-alt-text: "Convergence of the MAP algorithm: stopping criterion, residual, regularization term, lambda, precisions and shape parameter at each iteration."
convergenceplot(bayes)
```

The stopping criterion decreases regularly and the parameters reach a plateau: the algorithm has converged. The shape $q$ moves away from its initial value towards a sparser prior in a few iterations. By contrast, the algorithm below stops at the maximum number of iterations, and `solve` displays a warning:

```julia
#| fig-alt-text: "Convergence of the additive l1 regularization stopped after 100 iterations."
additive = solve(prob, Additive(Lq(1.0); λ = GCV()); R, trace = true)
convergenceplot(additive)
```

The residual, the regularization term and $lambda$ tell whether this matters. Here, they reach a plateau after about 50 iterations: the solution hardly changes any more and can be used, only the tolerance is not met yet. If they still drift, or oscillate, increase `maxiter` or change the rule or the starting point.

For a problem solved frequency by frequency, `convergenceplot(sol)` superimposes the stopping criteria of all the frequencies, and `convergenceplot(sol; sample = j)` details one of them.

= Convergence of the Markov chains

The `Gibbs` sampler does not converge to a solution, but to a probability distribution: `chainplot` draws the chains of the hyperparameters and their marginal densities.

```julia
#| fig-alt-text: "Four chains of the noise precision, of the signal precision and of the shape: superimposed for the first one, separated for the two others."
gibbs = solve(prob, Bayesian(Lq(1.0)), Gibbs(nsamples = 1000, burnin = 500, rng = Xoshiro(1)))
chainplot(gibbs)
```

The four chains of $tau_n$ are superimposed and have the same density: they sample the same distribution. Those of $tau_s$ and $q$ remain in different ranges, although each of them looks stationary: a single chain would not reveal the problem. $hat(R)$ (`R-hat`), well above 1.01, confirms it. The cause is the approximation used by default to draw the sources; the exact sampler removes it (see the #link("full-bayesian.html#exact-draws-of-the-sources")[full Bayesian inference tutorial]):

```julia
#| fig-alt-text: "Chains of the exact sampler, superimposed for the three hyperparameters."
exact = solve(prob, Bayesian(Lq(1.0)), Gibbs(nsamples = 2000, burnin = 1000, u_step = ScaleMixture(), rng = Xoshiro(1)))
chainplot(exact)
```

The chains now overlap, but those of $tau_s$ vary slowly: the draws are strongly correlated, hence the small effective sample size. Here, longer chains are the remedy.

#calepin.elements.callout(kind: "note")[
The figures remain readable with many groups, or with an `ARD` prior, which has one precision per component. `convergenceplot` then draws the minimum, the median and the maximum of the parameters, and `chainplot` a selection, mentioned above the panels: the groups of largest $hat(R)$, or the most active components for `ARD`. The keyword `groups` chooses others.
]

= Displaying solutions

The unknown can be real or complex, and depend on space, time or frequency. `solutionplot` relies on two keywords to describe it: `coords`, the coordinates of the points (rows of `u`), and `samples`, the frequencies or instants (columns of `u`).

#table(
  columns: (auto, auto, 1fr),
  align: left,
  table.header([*`u`*], [*`coords`*], [*Plot*]),
  [vector], [vector], [curve],
  [vector], [`n × 2` or `n × 3` matrix], [colored points of a surface or of a volume],
  [matrix], [vector], [map points × samples; curves along the samples with `points = [i, j]`; curve along the points with `sample = j`],
  [matrix], [`n × 2` or `n × 3` matrix], [colored points for `sample = j`],
)

For complex solutions, `component` selects the quantity displayed, the modulus by default. Several solutions are given as pairs `"name" => solution`:

```julia
#| fig-alt-text: "Real part and modulus of the Tikhonov and sparse solutions with the 95 % credible band of the Tikhonov solution."
solutionplot("Tikhonov" => tikhonov, "Multiplicative ℓ0.5" => sparse; coords = xu, reference = uref, component = (real, abs),
             interval = 0.95, axis = (; xlabel = "Position x (m)"))
```

The band is the 95 % credible interval of the solutions that have a posterior, here the Tikhonov one (`precision = true`). It does not contain the reference at the position of the force: the interval only accounts for the noise, given the prior, and not for a prior that does not fit the source. A narrow band is not a proof of accuracy.

The same function applies to space–frequency and space–time problems. The following examples display a field defined on a plate, for a problem with 48 points and 20 frequencies:

```julia
#| fig-alt-text: "Field on a plate at one frequency, as colored points: real part and modulus."
X = [(i, j) for i in range(0, 0.6, length = 8), j in range(0, 0.4, length = 6)]
plate = [first.(vec(X)) last.(vec(X))]                      # 48 × 2 matrix of coordinates
freqs = range(100, 480, length = 20)
U = [sin(π * x * f / 200) * sin(π * z / 0.4) * cis(x * f / 100) for (x, z) in eachrow(plate), f in freqs]
solutionplot(U; coords = plate, sample = 12, component = (real, abs), figure = (; size = (640, 640)),
             axis = (; xlabel = "x (m)", ylabel = "z (m)"))
```

```julia
#| fig-alt-text: "Spectra of the modulus at two points of the plate."
solutionplot(U; samples = freqs, points = [12, 21], axis = (; xlabel = "Frequency (Hz)"))
```

For meshes, surfaces or animations, `sol.u` can be passed to the functions of Makie.

#next-steps(
  card(icon: [📚], title: [Parameter choice rules], href: "../theory/regularization.html#parameter-choice", color: julia.blue)[Definition of the criteria displayed on this page.],
  card(icon: [🎲], title: [Full Bayesian inference], href: "full-bayesian.html", color: julia.green)[Reading the chains, starting points and exact draws.],
)
