#import "/.calepin/calepin.typ" as calepin
#import "/_lib/ui.typ": *
#show: math-html

#set document(title: [Full Bayesian inference])
#metadata((description: "Sampling the joint posterior of the sources and of the hyperparameters with the Gibbs sampler: chains, convergence diagnostics, credible intervals, formulations and initialization.")) <website-metadata>

#calepin.setup(fig-width: 100%)

```julia
#| echo: false
#| results: "hide"
#| message: false
#| warning: false
include(isfile("_lib/setup.jl") ? "_lib/setup.jl" : "../_lib/setup.jl")
```

#title()

The Bayesian formulation computes by default the *maximum a posteriori* (MAP): one value of the sources $bold(u)$, of the noise precision $tau_n$, of the signal precisions $tau_(s,g)$ and of the shapes $q_g$ of the priors. Its #link("uncertainty.html")[Gaussian approximation] then describes the uncertainty on $bold(u)$ *given* these hyperparameters. The full Bayesian inference goes one step further: it explores the joint posterior distribution $p(bold(u), tau_n, bold(tau_s), bold(q) | bold(y))$ with a Markov chain Monte Carlo (MCMC) algorithm @Aucejo2018c. The chain gives the posterior median and credible intervals of the sources, which account for the uncertainty on the hyperparameters, and the posterior distribution of every hyperparameter.

In `SourceEstimation.jl`, the full inference of a `Bayesian` formulation is selected by the algorithm `Gibbs()`, a hybrid Gibbs sampler described on the #link("../theory/bayesian.html#full-bayesian")[theory page].

#badges(
  badge(color: julia.green)[Gibbs],
  badge[Bayesian],
  badge(color: julia.purple)[credible_interval],
  badge(color: julia.red)[init],
  badge(color: julia.blue)[ARD],
)

#tutorial-info(
  learn: [how to sample the posterior of a reconstruction with `Gibbs`, read the chains and their convergence diagnostics, choose which hyperparameters are sampled, start the chains from any reconstruction, check that several chains agree ($hat(R)$), and draw the sources exactly with `ScaleMixture`.],
  prerequisites: [the #link("point-force.html")[Localizing a point force] and #link("uncertainty.html")[Uncertainty quantification] tutorials.],
  duration: [about 20 minutes.],
)

= A first chain

The beam of the previous tutorials is excited at a single frequency by two point forces of different amplitudes. The noise level is *not* given to the solver: the noise precision $tau_n$ is sampled with the other hyperparameters. The variance `σ²` of the added noise is only used to check the estimate of $tau_n$.

```julia
import StructuralVibration as SV
using StructuralVibration: Beam, ModalFRFProblem, modefreq, modeshape, agwn

beam = Beam(1.0, 3e-4, 2.5e-9, 2.1e11, 7850.)
ωn, kn = modefreq(beam, 5000.)
grid(n) = collect(range(0, 1, length = n + 2)[2:end-1]) # n equally spaced interior points
xm, xu = grid(40), grid(31)
ϕm, ϕu = modeshape(beam, kn, xm), modeshape(beam, kn, xu)
f0 = (ωn[5] + ωn[6]) / 4π
H = SV.solve(ModalFRFProblem(ωn, 0.01, f0, ϕm, ϕu); quantity = SV.Acceleration(), progress = false).u[:, :, 1];

uref = zeros(eltype(H), 31)
uref[9], uref[22] = 1.0, 0.6
y0 = H * uref
Random.seed!(3)
y = agwn(y0, 25)
σ² = noise_variance(y0, 25)
prob = InverseProblem(H, y)
```

The sampler takes the formulation of the MAP and the algorithm `Gibbs`, whose keywords set the length of the chain: `burnin` iterations are discarded, then one iteration every `thin` is kept until `nsamples` draws. By default, `Gibbs` runs four chains from different starting points, whose agreement is the most reliable check of convergence (see #link("#several-chains")[Several chains] below); let us start with a single one (`nchains = 1`). Passing a random number generator makes the result reproducible.

```julia
alg = Gibbs(nsamples = 5000, burnin = 2000, nchains = 1, rng = Xoshiro(1))
sol = solve(prob, Bayesian(Lq(1.0)), alg)
```

The prior `Lq(1.0)` only gives the *initial* shape: as in the MAP, $q$ is estimated (sampled here), within `shape_bounds = (0.05, 2.0)`. The result is an `InverseSolution` like any other:

- `sol.u` is the posterior median of the sources, entry by entry;
- `sol.hyper` holds the posterior medians of $tau_n$, $tau_s$ and $q$, and the convergence diagnostics;
- `sol.posterior` holds the chains: `u` (`nu × ns × nsamples`, the draws of all the chains one after the other with several chains), `τn`, `τs` and `q` (one row per group).

```julia
@printf "posterior medians: τn σ² = %.2f, τs = %.1f, q = %.2f\n" sol.hyper.τn * σ² only(sol.hyper.τs) only(sol.hyper.q)
@printf "relative error of the posterior median: %.1f %%\n" relative_error(uref, sol)
```

The noise precision is recovered ($tau_n space.thin sigma^2 approx 1$) and the shape is small: the posterior favors a very sparse prior, which fits the two point forces.

= Reading the chains

A chain must be checked before its draws are used. The *trace* of each hyperparameter should look like stationary noise around a constant level, without trend, and its histogram approximates its marginal posterior distribution.

```julia
#| fig-alt-text: "Traces and histograms of the chains of the noise precision, of the signal precision and of the shape parameter."
P = sol.posterior
chains = [("τn σ²", P.τn .* σ², JULIA_COLORS.blue), ("τs", P.τs[1, :], JULIA_COLORS.red), ("q", P.q[1, :], JULIA_COLORS.green)]
fig = Figure(size = (840, 520))
for (i, (name, c, color)) in enumerate(chains)
    ax = Axis(fig[i, 1], ylabel = name, xlabel = i == 3 ? "Draw" : "")
    lines!(ax, c, color = color, linewidth = 0.6)
    axh = Axis(fig[i, 2], xlabel = i == 3 ? "Density" : "")
    hist!(axh, c, bins = 40, normalization = :pdf, direction = :x, color = (color, 0.6))
    linkyaxes!(ax, axh)
    hideydecorations!(axh, grid = false)
    xlims!(ax, [1, length(c)])
    i < 3 && hidexdecorations!(ax, grid = false)   # same draw axis for the three chains
end
colsize!(fig.layout, 2, Relative(0.25))
colgap!(fig.layout, 1, 50)
fig
```

Three diagnostics quantify this inspection, for each sampled hyperparameter:

- the *effective sample size* `ess_*`: the draws of a chain are correlated, and the ESS is the number of independent draws that would carry the same information (bulk ESS of Ref.~@Vehtari2021). A few hundred is enough for medians and 95 % intervals;
- the *Geweke z-score* `geweke_*` compares the mean of the first 10 % of the chain with that of the last 50 %. For a stationary chain, $|z| < 2$; with a single chain, `sol.converged` is true when this holds for every sampled hyperparameter;
- the *potential scale reduction* $hat(R)$ `rhat_*` compares the variances between and within chains (here, the two halves of the chain), after replacing the draws by the normal scores of their ranks @Gelman1992 @Vehtari2021. Chains that sample the same distribution give $hat(R) approx 1$; it is the convergence criterion with several chains ($hat(R) < 1.01$).

`solve` warns when one of these tests fails, or when an effective sample size is below 100.

For estimated shapes, `acceptance_q` is the acceptance rate of the Hamiltonian Monte Carlo updates of $q$, whose step size is tuned during the burn-in towards 0.65.

```julia
h = sol.hyper
@printf "ESS: τn = %.0f, τs = %.0f, q = %.0f\n" h.ess_τn only(h.ess_τs) only(h.ess_q)
@printf "R̂ (split chain): τn = %.3f, τs = %.3f, q = %.3f\n" h.rhat_τn only(h.rhat_τs) only(h.rhat_q)
@printf "Geweke z: τn = %.2f, τs = %.2f, q = %.2f (converged: %s)\n" h.geweke_τn only(h.geweke_τs) only(h.geweke_q) sol.converged
@printf "acceptance rate of q: %.2f\n" only(h.acceptance_q)
```

The chains of $tau_s$ and $q$ are much more correlated than that of $tau_n$ (lower ESS): the two parameters of the prior are strongly dependent, a large shape going with a large precision. 5000 draws leave far fewer effectively independent ones, from a few tens to a few hundred depending on the seed: enough for the medians, but reliable intervals on $tau_s$ and $q$ need longer chains. When the ESS is too small or $|z| > 2$, increase `burnin` and `nsamples`.

= Credible intervals

The functions of the #link("uncertainty.html")[uncertainty tutorial] accept the solution of the sampler: `credible_interval`, `posterior_std` and `posterior_samples` use the draws of the chain instead of the Gaussian approximation. Let us compare the intervals of the chain with those of the Gaussian approximation at the MAP, which assumes the hyperparameters known:

```julia
smap = solve(prob, Bayesian(Lq(1.0)); precision = true)
lo, up = credible_interval(sol; level = 0.95)
lo_m, up_m = credible_interval(smap; level = 0.95);
```

```julia
#| fig-alt-text: "Real part of the posterior median with the 95 % credible intervals of the chain, and posterior standard deviation per position for the chain and for the Gaussian approximation at the MAP."
fig = Figure(size = (840, 380))
ax = Axis(fig[1, 1], xlabel = "Position x (m)", ylabel = "Re(u) (N)", title = "Posterior median")
band!(ax, xu, real.(lo), real.(up), color = (JULIA_COLORS.green, 0.3), label = "95 % interval (Gibbs)")
lines!(ax, xu, real.(uref), color = FG, linestyle = :dash, label = "Reference")
scatterlines!(ax, xu, real.(sol.u), color = JULIA_COLORS.green, markersize = 6, label = "Posterior median")
Legend(fig[2, 1], ax, orientation = :horizontal, nbanks = 2, framevisible = false)
ax2 = Axis(fig[1, 2], xlabel = "Position x (m)", ylabel = "Standard deviation (N)", yscale = log10, title = "Posterior spread")
scatterlines!(ax2, xu, posterior_std(sol), color = JULIA_COLORS.green, markersize = 6, label = "Gibbs")
scatterlines!(ax2, xu, posterior_std(smap), color = JULIA_COLORS.purple, markersize = 6, label = "Gaussian approximation (MAP)")
Legend(fig[2, 2], ax2, orientation = :horizontal, nbanks = 2, framevisible = false)
fig
```

```julia
inside(lo, up) = count(real.(lo) .<= real.(uref) .<= real.(up)) + count(imag.(lo) .<= imag.(uref) .<= imag.(up))
@printf "reference values inside the 95 %% intervals (real and imaginary parts): Gibbs %d / %d, MAP %d / %d\n" inside(lo, up) 2length(uref) inside(lo_m, up_m) 2length(uref)
forces = [9, 22]
@printf "standard deviation at the forces: Gibbs %.4f, %.4f N; MAP %.4f, %.4f N\n" posterior_std(sol)[forces]... posterior_std(smap)[forces]...
```

The spread of the chain includes the uncertainty on $tau_n$, $tau_s$ and $q$, which the Gaussian approximation ignores. Here, it adds little: at 25 dB, the data determine the noise level and the two forces well. The spread of the chain at the forces is even smaller than that of the Gaussian approximation, in which the neighbouring points keep a larger variance. Away from the forces, the sparse prior drives the sources to zero and both spreads are much smaller, the more so for the chain. All the reference values lie inside the 95 % intervals. The difference between the two approaches grows with the uncertainty on the hyperparameters: fewer measurements, a lower signal-to-noise ratio, or a prior whose parameters are poorly determined by the data.

= Which hyperparameters are sampled

Any hyperparameter fixed in `Bayesian` is not sampled. Three formulations of Ref.~@Aucejo2018c follow:

#html.elem("div", attrs: (class: "se-table se-table-center"))[#table(
  columns: 3,
  align: center,
  table.header([*Formulation*], [*Specification*], [*Sampled*]),
  [complete], [`Bayesian(prior)`], [$bold(u)$, $tau_n$, $tau_(s,g)$, $q_g$],
  [extended], [`Bayesian(prior; q = Fixed())`], [$bold(u)$, $tau_n$, $tau_(s,g)$],
  [standard], [`Bayesian(prior; τn = …, τs = …, q = Fixed())`], [$bold(u)$],
)]

The noise precision is also fixed when the noise covariance `R` is given (`R` is then taken as exact, $tau_n = 1$), unless `τn = Estimated()`. Let us compare the three formulations, the standard one using the posterior medians of the complete chain as known hyperparameters:

```julia
#| warning: false
τn_hat, τs_hat, q_hat = sol.hyper.τn, only(sol.hyper.τs), only(sol.hyper.q)
formulations = [
    "complete" => Bayesian(Lq(1.0)),
    "extended" => Bayesian(Lq(1.0); q = Fixed()),
    "standard" => Bayesian(Lq(q_hat); τn = τn_hat, τs = τs_hat, q = Fixed()),
]
sols = [name => solve(prob, f, alg) for (name, f) in formulations];
```

These single chains are short: for some formulations, `solve` warns that the effective sample sizes of $tau_s$ and $q$ are below 100 (warnings not shown here), so that the table below is indicative.

```julia
#| echo: false
#| results: "typst"
width(s) = (ci = credible_interval(s); mean(real.(ci[2] .- ci[1])))
typst_table(["Formulation", "Relative error", "Mean width of the 95 % intervals (real part)", "Reference values inside"],
[(name, @sprintf("%.1f %%", relative_error(uref, s)), @sprintf("%.3f N", width(s)),
@sprintf("%d / %d", inside(credible_interval(s)...), 2length(uref))) for (name, s) in sols])
```

With the shape fixed at $q = 1$, the extended formulation keeps the bias of the $ell_1$ prior on this very sparse field: its error is an order of magnitude larger. The standard formulation, which knows the right hyperparameters, gives an error close to that of the complete one but narrower intervals, since it ignores their uncertainty.

#calepin.elements.callout(kind: "warning")[
Sampling the shapes is reliable for sparse sources like these ones, but not for distributed sources on ill-posed problems. For the sources $bold(u)$, the sampler uses the Gaussian approximation of their full conditional at its mode, as in Ref.~@Aucejo2018c. Near zero, this approximation is very concentrated, which favors smaller shapes, and so on: the shape of a distributed region can collapse. On the mixed excitation of the #link("uncertainty.html#full-bayesian-inference")[uncertainty tutorial], the complete formulation gives the results below. Always check the chains of the shapes, `sol.posterior.q`, and fix the shapes of distributed regions, or draw the sources exactly (#link("#exact-draws-of-the-sources")[see below]).
]

```julia
uref2 = zeros(eltype(H), 31); uref2[6] = 1.0; uref2[17:29] .= 0.3 .* sin.(π .* (1:13) ./ 14)
y02 = H * uref2
G = Groups(setdiff(1:31, 17:29) => Lq(1.0), 17:29 => Lq(2.0))
lines = map(["complete" => Bayesian(G), "extended" => Bayesian(G; q = Fixed())]) do (name, f)
    s = solve(InverseProblem(H, agwn(y02, 30)), f, alg; R = noise_variance(y02, 30) * I)
    @sprintf("%s: q = %s, relative error %.0f %%", name, string(round.(s.hyper.q, digits = 2)), relative_error(uref2, s))
end
print(join(lines, "\n"))
```

The shape of the distributed region falls from 2 to well below 1, and the reconstruction is lost, whereas the extended formulation (`q = Fixed()`) works.

= Starting the chain

A chain needs a starting point. By default, as in Ref.~@Aucejo2018c, it starts from the MAP of the same formulation with the shapes fixed at the values of the prior (here, the MAP of `Bayesian(Lq(1.0); q = Fixed())`). The keyword `init` of `solve` starts it from any other reconstruction:

- a formulation, solved first with the same `R`, `tol` and `maxiter`: `init = Multiplicative(Lq(1.0))`, `init = Additive(Lq(2.0); λ = GCV())`…;
- an `InverseSolution` already computed, of the same problem: `init = smap`.

The sources and the noise precision of the starting solution give $bold(u)^((0))$ and $tau_n^((0))$; the signal precisions start at the mode of their distribution given $bold(u)^((0))$.

```julia
starts = [
    "default (MAP, q fixed)"  => nothing,
    "MAP with estimated q"     => smap,
    "Tikhonov (GCV)"           => Additive(Lq(2.0); λ = GCV()),
]
chains_init = [name => solve(prob, Bayesian(Lq(1.0)), alg; init) for (name, init) in starts];
```

```julia
#| fig-alt-text: "Chains of the shape parameter started from three different reconstructions."
fig = Figure(size = (840, 300))
ax = Axis(fig[1, 1], xlabel = "Draw", ylabel = "q")
for ((name, s), color) in zip(chains_init, [JULIA_COLORS.green, JULIA_COLORS.blue, JULIA_COLORS.red])
    lines!(ax, s.posterior.q[1, :], color = (color, 0.8), linewidth = 0.8, label = name)
end
xlims!(ax, [1, length(chains_init[1][2].posterior.q[1, :])])
Legend(fig[1, 2], ax, framevisible = false)
fig
```

```julia
print(join((@sprintf("%-24s error %5.1f %%, median q = %.2f, Geweke z(q) = %5.2f, converged: %s", name, relative_error(uref, s), only(s.hyper.q), only(s.hyper.geweke_q), s.converged) for (name, s) in chains_init), "\n"))
```

The Geweke test does not reveal the problem: it compares each chain with itself only, and it accepts the chain started from the Tikhonov solution, the least accurate of the three. The chains do not sample the same distribution: their shapes stay in three distinct ranges, and the chain started from the smooth Tikhonov solution gives a larger shape and a larger error. Longer chains or other seeds do not change this. The cause is the Gaussian approximation used to draw the sources: the components that are close to zero get very large weights, so that their draws stay close to zero. The chain keeps the support of its starting point, and the posterior it explores depends on it.

Two practical consequences follow. First, a single-chain diagnostic cannot detect this: compare chains started from different reconstructions, as above, before trusting the intervals on the hyperparameters; this is what several chains do (next section). Second, start the chain from a solution consistent with the prior. For a sparse prior, the default start (the MAP with the shape of the prior) or a multiplicative $ell_1$ solution is a better choice than a smooth Tikhonov solution. The section after next removes the cause.

= Several chains

By default (`nchains = 4`), `Gibbs` runs four chains in parallel, on the Julia threads (start Julia with `julia -t auto`). The first one starts from `init`, or from the default starting point; the others start from random perturbations of it, large enough to change the support of a sparse start while keeping a reasonable fit of the data. Their draws are pooled in `sol.posterior`, and the $hat(R)$ of each hyperparameter measures their agreement: chains that depend on their starting point, like those of the previous section, give $hat(R) >> 1.01$, `sol.converged` is false and `solve` warns.

```julia
s4 = solve(prob, Bayesian(Lq(1.0)), Gibbs(nsamples = 5000, burnin = 2000, rng = Xoshiro(1)))
@printf "4 chains, default starts: R̂ τn = %.3f, τs = %.3f, q = %.3f, converged: %s\n" s4.hyper.rhat_τn only(s4.hyper.rhat_τs) only(s4.hyper.rhat_q) s4.converged
```

The starting points can also be given explicitly, one per chain, as a vector `init`: the three reconstructions of the previous section, run as the three chains of one solve, are detected the same way.

```julia
s3 = solve(prob, Bayesian(Lq(1.0)), Gibbs(nsamples = 5000, burnin = 2000, nchains = 3, rng = Xoshiro(1)); init = last.(starts))
@printf "3 chains, init = [default, MAP, Tikhonov]: R̂ q = %.2f, converged: %s\n" only(s3.hyper.rhat_q) s3.converged
```

$hat(R)$ does not make the chains converge: it tells when their draws should not be trusted. The cost is proportional to the number of chains, with no increase of the computation time if there are as many threads as chains.

= Exact draws of the sources

The dependence on the starting point and the collapse of the shapes both come from the Gaussian approximation of the full conditional of $bold(u)$. The option `u_step = ScaleMixture()` of `Gibbs` avoids it: the generalized Gaussian prior is written as a mixture of Gaussian distributions, with one latent precision per component of $bold(L) bold(u)$, drawn at each iteration. Given these precisions, the full conditional of $bold(u)$ is exactly Gaussian, so that the chain samples the exact posterior (see the #link("../theory/bayesian.html#exact-draws-of-the-sources-scale-mixture")[theory page]). It requires shapes $0 < q_g <= 2$, which is the default range of `shape_bounds`. Each iteration costs one linear solve instead of an IR loop.

Let us run the three starting points again, as the three chains of one solve, with exact draws. Near the lower bound of `shape_bounds`, where the posterior of the shape of these point forces concentrates, the shape mixes more slowly than the noise precision: the chains are longer, 20000 iterations after a burn-in of 5000 (2500 with the default starting points below), of which one in eight is kept.

```julia
algx = Gibbs(u_step = ScaleMixture(), nsamples = 2500, burnin = 2500, thin = 8, rng = Xoshiro(1))
sx3 = solve(prob, Bayesian(Lq(1.0)), Gibbs(u_step = ScaleMixture(), nsamples = 2500, burnin = 5000, thin = 8, nchains = 3, rng = Xoshiro(1)); init = last.(starts))
chains_exact = [name => view(sx3.posterior.q, 1, (k - 1) * 2500 + 1:k * 2500) for (k, (name, _)) in enumerate(starts)];
```

```julia
#| fig-alt-text: "Chains of the shape parameter started from three different reconstructions, with the Gaussian approximation of the sources (left) and with exact draws (right)."
fig = Figure(size = (840, 340))
colors = [JULIA_COLORS.green, JULIA_COLORS.blue, JULIA_COLORS.red]
axes = [Axis(fig[1, i], xlabel = "Draw", ylabel = i == 1 ? "q" : "", title = t)
        for (i, t) in enumerate(["ModeApproximation()", "ScaleMixture()"])]
qchains = [[name => s.posterior.q[1, :] for (name, s) in chains_init], chains_exact]
for (ax, chs) in zip(axes, qchains), ((name, c), color) in zip(chs, colors)
    lines!(ax, c, color = (color, 0.8), linewidth = 0.8, label = name)
    xlims!(ax, [1, length(c)])
end
linkyaxes!(axes...)
hideydecorations!(axes[2], grid = false)
colgap!(fig.layout, 1, 40)
Legend(fig[2, 1:2], axes[1], orientation = :horizontal, framevisible = false)
fig
```

```julia
lines = [@sprintf("%-24s median q = %.3f, 95 %% interval of q = [%.3f, %.3f]", name, median(c), quantile(c, [0.025, 0.975])...) for (name, c) in chains_exact]
push!(lines, @sprintf("pooled chains: error %.1f %%, R̂ τn = %.3f, τs = %.3f, q = %.3f, ESS(q) = %.0f, converged: %s", relative_error(uref, sx3), sx3.hyper.rhat_τn, only(sx3.hyper.rhat_τs), only(sx3.hyper.rhat_q), only(sx3.hyper.ess_q), sx3.converged))
print(join(lines, "\n"))
```

The three chains now explore the same region of shapes, whatever their starting point, and the $hat(R)$ of $q$ confirms their agreement: the Tikhonov start no longer biases the result. The signal precision $tau_s$ mixes more slowly: its $hat(R)$ can remain slightly above 1.01, in which case `solve` warns. The same holds with the default dispersed starting points:

```julia
sx = solve(prob, Bayesian(Lq(1.0)), algx)
@printf "4 chains, default starts: error %.1f %%, R̂ q = %.3f, ESS(q) = %.0f, converged: %s\n" relative_error(uref, sx) only(sx.hyper.rhat_q) only(sx.hyper.ess_q) sx.converged
```

The exact posterior also differs from the Gaussian approximation in its spread: the approximation gives almost zero variances to the components of the mode close to zero, which the exact draws do not.

```julia
@printf "mean width of the 95 %% intervals (real part): ModeApproximation %.3f N, ScaleMixture %.3f N\n" width(sol) width(sx)
@printf "reference values inside the 95 %% intervals: ModeApproximation %d / %d, ScaleMixture %d / %d\n" inside(credible_interval(sol)...) 2length(uref) inside(credible_interval(sx)...) 2length(uref)
```

On the mixed excitation of the warning above, the exact sampler no longer makes the shape of the distributed region collapse, and the complete formulation becomes usable. (The single chain of `ModeApproximation()` is only checked by the Geweke test; the four chains of `ScaleMixture()` by $hat(R)$, which may slightly exceed 1.01 for these chain lengths: `solve` then warns.)

```julia
prob2 = InverseProblem(H, agwn(y02, 30))
R2 = noise_variance(y02, 30) * I
mixed = [name => solve(prob2, Bayesian(G), a; R = R2) for (name, a) in ["ModeApproximation()" => alg, "ScaleMixture()" => algx]]
lines = map(mixed) do (name, s)
    @sprintf("%-20s q = %s, relative error %.0f %%, largest R̂ = %.3f", name, string(round.(s.hyper.q, digits = 2)), relative_error(uref2, s), maximum(filter(isfinite, [s.hyper.rhat_τn; s.hyper.rhat_τs; s.hyper.rhat_q])))
end
print(join(lines, "\n"))
```

The posterior medians of the excitation field given by the two samplers are compared below, for the two point forces (left) and for the mixed excitation (right); the table that follows gives the relative errors of these medians.

```julia
#| fig-alt-text: "Real part of the posterior medians of the excitation field given by ModeApproximation and ScaleMixture, compared with the reference, for the two point forces (left) and for the mixed excitation (right)."
fig = Figure(size = (840, 380))
cases = [("Two point forces", uref, [sol, sx]), ("Mixed excitation", uref2, last.(mixed))]
axes = [Axis(fig[1, i], xlabel = "Position x (m)", ylabel = i == 1 ? "Re(u) (N)" : "", title = t) for (i, (t, _, _)) in enumerate(cases)]
for (ax, (_, ur, ss)) in zip(axes, cases)
    lines!(ax, xu, real.(ur), color = FG, linestyle = :dash, label = "Reference")
    for (s, name, color) in zip(ss, ["ModeApproximation()", "ScaleMixture()"], [JULIA_COLORS.purple, JULIA_COLORS.green])
        scatterlines!(ax, xu, real.(s.u), color = color, markersize = 6, label = name)
    end
end
colgap!(fig.layout, 1, 40)
Legend(fig[2, 1:2], axes[1], orientation = :horizontal, framevisible = false)
fig
```

```julia
#| echo: false
#| results: "typst"
typst_table(["Excitation", "ModeApproximation()", "ScaleMixture()"],
[(t, (@sprintf("%.1f %%", relative_error(ur, s)) for s in ss)...) for (t, ur, ss) in cases])
```

On the two point forces, the two medians are almost identical. On the mixed excitation, the collapse of the shape of the distributed region makes the median of `ModeApproximation()` break the half-sine into isolated peaks, whereas that of `ScaleMixture()` follows the reference.

The posterior median is not a sparse estimate, though: the median of a sparsity-promoting posterior spreads over the components that the data do not determine, unlike its MAP. With the shape fixed at $q = 1$ (extended formulation), whose prior is not sparse enough for these two point forces, the exact median can thus be far from the reference. Use `ScaleMixture()` to get exact credible intervals and an unbiased posterior of the hyperparameters, and the MAP for a sparse point estimate.

== Which algorithm for a mixed excitation? <mixed-choice>

A single realization of the noise does not tell which method to prefer. The mixed excitation is reconstructed again for 64 realizations, with the shapes either estimated or fixed, by the MAP and by both samplers. This code is not run when the page is built, because of its cost (about one minute with 14 threads, more than ten with a single one):

```julia
#| eval: false
σ2 = noise_variance(y02, 30)
noise(k) = sqrt(σ2) * randn(Xoshiro(k), ComplexF64, length(y02))
priors(q) = Groups(setdiff(1:31, 17:29) => Lq(q), 17:29 => Lq(2.0))
shapes = ["estimated" => Bayesian(priors(1.0)),
          "fixed, (1, 2)" => Bayesian(priors(1.0); q = Fixed()),
          "fixed, (0.5, 2)" => Bayesian(priors(0.5); q = Fixed())]
algorithms(k) = (MAP(),
                 Gibbs(nsamples = 5000, burnin = 2000, nchains = 1, rng = Xoshiro(k)),
                 Gibbs(u_step = ScaleMixture(), nsamples = 2500, burnin = 2500, thin = 8, nchains = 2, rng = Xoshiro(k)))

errors = zeros(3, 3, 64)                              # shapes × algorithms × noises
Threads.@threads for k in 1:64
    p = InverseProblem(H, y02 + noise(k))
    for (i, (_, f)) in enumerate(shapes), (j, a) in enumerate(algorithms(k))
        errors[i, j, k] = relative_error(uref2, solve(p, f, a; R = σ2 * I))
    end
end
```

The table gives the median of the relative error, the interval containing 80 % of the errors (10 % and 90 % quantiles) and the number of failures, i.e. of errors larger than 50 %.

#html.elem("div", attrs: (class: "se-table se-table-center"))[#table(
  columns: 5,
  align: center,
  table.header([*Shapes*], [*Algorithm*], [*Median error*], [*80 % of the errors*], [*Failures*]),
  [estimated], [`MAP()`], [14 %], [9–26 %], [6 / 64],
  [estimated], [`ModeApproximation()`], [65 %], [33–86 %], [49 / 64],
  [estimated], [`ScaleMixture()`], [17 %], [11–27 %], [0 / 64],
  [fixed, $(1, 2)$], [`MAP()`], [18 %], [13–24 %], [0 / 64],
  [fixed, $(1, 2)$], [`ModeApproximation()`], [20 %], [13–29 %], [0 / 64],
  [fixed, $(1, 2)$], [`ScaleMixture()`], [40 %], [33–51 %], [7 / 64],
  [fixed, $(0.5, 2)$], [`MAP()`], [14 %], [9–20 %], [1 / 64],
  [fixed, $(0.5, 2)$], [`ModeApproximation()`], [16 %], [10–27 %], [1 / 64],
  [fixed, $(0.5, 2)$], [`ScaleMixture()`], [19 %], [13–27 %], [0 / 64],
)]

- With estimated shapes, the MAP is the most accurate in most cases, but it fails for some realizations. The exact draws are slightly less accurate and never fail here: the shape of the distributed region does not collapse. `ModeApproximation()` fails most of the time.
- With suitable fixed shapes, the exact draws do not improve the reconstruction. The remaining error lies mostly in the distributed region, which the data do not fully determine: a better sampler adds no information.
- With $q = 1$ fixed for the point force, the exact median is worse than the approximate one. The posterior spreads the force over the neighbouring points, as explained above. The approximation keeps the draws close to the mode, which helps the reconstruction here, but it is not the exact posterior.

In practice, for a mixed excitation:

- if the location of the distributed region is known, fix the shapes and use the MAP, which is accurate and rarely fails;
- if the shapes are unknown, compare the MAP with `Gibbs(u_step = ScaleMixture())`: a large difference between both reveals a failure of the MAP;
- for credible intervals with estimated shapes, use `Gibbs(u_step = ScaleMixture())`.

= Element-wise prior (ARD)

With the element-wise Gaussian prior `ARD`, each component has its own precision $tau_(s i)$. All the full conditionals are then standard distributions (Gamma for the precisions, Gaussian for $bold(u)$): the sampler is exact, and faster since no reweighting is needed. The chain starts by default from the relevance vector regression (the MAP of `Bayesian(ARD())`).

```julia
sard = solve(prob, Bayesian(ARD()), alg)
@printf "relative error %.1f %%, τn σ² = %.2f, Geweke z(τn) = %.2f, ESS(τn) = %.0f\n" relative_error(uref, sard) sard.hyper.τn * σ² sard.hyper.geweke_τn sard.hyper.ess_τn
```

`sard.posterior.τs` holds the chains of the element-wise precisions, one row per component, and `sard.hyper.τs` their medians. The convergence flag only checks the chain of $tau_n$: with many element-wise precisions, some of them, those of the null components, wander over a very wide range, as their posterior is close to the hyperprior.

= Space–frequency problems

For a space–frequency problem with a prior `Lq` (independent frequencies), the sampler runs its chains independently at each frequency, in parallel (start Julia with several threads, `julia -t auto`). Each chain has its own random number generator, seeded from `rng`, so that the result stays reproducible. Medians, diagnostics and convergence flags are then given per frequency.

```julia
freqs = range(50, 2000, length = 20)
FRF = SV.solve(ModalFRFProblem(ωn, 0.01, freqs, ϕm, ϕu); quantity = SV.Acceleration(), progress = false).u
Uref = zeros(ComplexF64, 31, length(freqs))
Uref[9, :] .= 1
Uref[22, :] .= 0.6
Y0 = reduce(hcat, [FRF[:, :, j] * Uref[:, j] for j in eachindex(freqs)])
Y = agwn(Y0, 25)
probf = InverseProblem(FRF, Y)

algf = Gibbs(nsamples = 2000, burnin = 1000, nchains = 1, rng = Xoshiro(1))
smapf = solve(probf, Bayesian(Lq(1.0)))
sf_default = solve(probf, Bayesian(Lq(1.0)), algf)
sf_l1 = solve(probf, Bayesian(Lq(1.0)), algf; init = Multiplicative(Lq(1.0)))
size(sf_l1.u), size(sf_l1.hyper.q), count(sf_l1.hyper.converged)
```

```julia
#| fig-alt-text: "Relative error per frequency of the MAP and of the Gibbs sampler started from two reconstructions, and posterior median of the shape per frequency."
errf(U) = [100norm(U[:, j] - Uref[:, j]) / norm(Uref[:, j]) for j in eachindex(freqs)]
fig = Figure(size = (840, 380))
ax = Axis(fig[1, 1], xlabel = "Frequency (Hz)", ylabel = "Relative error (%)")
scatterlines!(ax, freqs, errf(smapf.u), color = JULIA_COLORS.purple, label = "MAP")
scatterlines!(ax, freqs, errf(sf_default.u), color = JULIA_COLORS.red, label = "Gibbs, default start")
scatterlines!(ax, freqs, errf(sf_l1.u), color = JULIA_COLORS.green, label = "Gibbs, init = Multiplicative(Lq(1.0))")
ax2 = Axis(fig[1, 2], xlabel = "Frequency (Hz)", ylabel = "Median of q")
scatterlines!(ax2, freqs, vec(sf_default.hyper.q), color = JULIA_COLORS.red)
scatterlines!(ax2, freqs, vec(sf_l1.hyper.q), color = JULIA_COLORS.green)
Legend(fig[2, 1:2], ax, orientation = :horizontal, framevisible = false)
fig
```

Below 300 Hz, no method separates the two forces. Above, the chains started from the multiplicative $ell_1$ solution recover them at every frequency, and so do the MAP and the chains with the default start. Below 300 Hz, the default start, the MAP with the shape fixed at $q = 1$, is null: started from $bold(u) = bold(0)$, a chain stays there (error of 100 %), as explained in #link("#starting-the-chain")[Starting the chain]. When the default start looks degenerate (a reconstruction close to zero), give `init` explicitly. The warnings of `solve` above gather the frequencies where the diagnostics of these single, short chains fail; with several chains per frequency, $hat(R)$ would also flag the frequencies where the chains depend on their start.

= Practical advice

- Run the MAP first: it is much cheaper, and its hyperparameters tell what to expect from the chain.
- Keep several chains (default `nchains = 4`, with as many Julia threads) and check `sol.converged` ($hat(R) < 1.01$), the effective sample sizes and the traces of `sol.posterior` before using the draws. A few hundred effective draws are enough for medians and 95 % intervals.
- For distributed regions, fix the shapes (`q = Fixed()`) when they are known, the MAP being then sufficient for the reconstruction. Otherwise, sample them with exact draws of the sources (`Gibbs(u_step = ScaleMixture())`) and long chains (see the #link(<mixed-choice>)[comparison] on a mixed excitation).
- Start the chains from a solution consistent with the prior (`init`, or one per chain), and lengthen `burnin` and `nsamples` when $hat(R)$ or the Geweke z-scores are large.
- `thin` reduces the memory taken by the chains of $bold(u)$, of size `nu × ns × (nchains × nsamples)`, without improving the estimates.

#next-steps(
  card(icon: [🔔], title: [Full Bayesian inference], href: "../theory/bayesian.html#full-bayesian", color: julia.green)[The hybrid Gibbs sampler, its conditionals and diagnostics.],
  card(icon: [📊], title: [Uncertainty quantification], href: "uncertainty.html", color: julia.red)[The Gaussian approximation of the posterior.],
)

#bibliography("/refs.bib", title: [References], style: "ieee")
