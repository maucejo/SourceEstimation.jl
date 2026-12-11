# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Overview

SourceEstimation.jl solves regularized linear inverse problems `y = H u + n` (force reconstruction / source identification in structural dynamics and acoustics). It ports the methods of the author's papers (JSV 2014, MSSP 2016–2021, PDFs in `papers/`, git-ignored). When a method is ported from a paper, comments and test names cite it (e.g. "MSSP 2018", "port of lpq_reg"); keep that convention.

The user writes in French; code, docstrings, comments and documentation are in English.

## Commands

```sh
# Tests (single file test/runtests.jl, Makie is a test target)
julia --project -e 'using Pkg; Pkg.test()'
julia --project -e 'using Pkg; Pkg.test(julia_args = ["-t", "auto"])'   # exercise the threaded paths

# Run one testset: no filtering mechanism exists — run the file directly in a REPL
# (`include("test/runtests.jl")` after `using Pkg; Pkg.activate(".")` + test deps),
# or temporarily copy the relevant @testset into a scratch script.

# Documentation (Calepin + Typst + executed Julia chunks through an IJulia kernel)
cd docs && ./build.sh            # uv sync, Pkg.instantiate, generate API page, calepin compile
cd docs && ./build.sh --force    # re-execute every Julia chunk (chunk results are cached)
cd docs && ./build.sh --serve    # live preview
julia --project=docs docs/_lib/make_api.jl   # regenerate docs/reference/api.typ only

just publish-gh                  # push docs/_site to gh-pages (scripts/publish-docs.sh)
```

The `just test` / `just add-test` recipes call `tt` (tytanic, a Typst test runner) and are not the Julia test suite.

## Architecture

The public API is one verb and a few nouns: `solve(InverseProblem(H, y), formulation[, algorithm]; R, precision, tol, maxiter, init)`. Everything is driven by multiple dispatch on small singleton/parametric types; `src/SourceEstimation.jl` lists the include order (types → internal utils → indicators → visualization → solvers), which matters because later files dispatch on earlier types.

**Types (`src/types/`)**
- `InverseProblem` wraps `H` in a `LinearOperator`: `DenseOperator` (single frequency, generic, or space–time where `y` is a matrix and `H` acts on `vec(U)`), `BlockDiagonalOperator` (space–frequency: vector of FRF matrices or 3D array, one block per frequency), `SparseOperator` (assembled problems).
- Priors (`RegularizationTerm`): `Lq`, `Lpq`, `ARD` (element-wise Gaussian prior, Bayesian only; `ARDPrior` = `ARD` or `Groups` of `ARD` only) (mixed norm; with `Lc` an operator along the samples/columns), `Groups` (region => term pairs, one smoothing operator `L` per group, assembled internally into a global operator by `utils/smoothing.jl`).
- Formulations: `Additive` (λ chosen by a `ParameterChoice`), `Multiplicative` (`SumCoupling` = OMR, `ProductCoupling` = MPMR via `multiparameter = true`), `Bayesian` (hyperparameters `Estimated()` or `Fixed`).
- Algorithms: `IR` (additive/multiplicative), `MAP` (Bayesian with `Lq`) and the internal, non-exported `ElementWise` (Bayesian with `ARD` = RVR); `default_algorithm` picks one per formulation and prior.

**Resolution strategy (`src/solvers/strategy.jl`)** — the key piece to understand before touching solvers:
1. `sample_coupling(prior)` → `IndependentSamples` (Lq only), `CoupledSamples` (any `Lpq`), `SmoothedSamples` (any `Lpq` with `Lc`); `Groups` reduce to the strongest.
2. `strategy(prob, f)` combines operator type and coupling → `PerSample` (independent frequencies, solved in parallel with `Threads.@threads`, results stacked as columns), `Joint` (solved as a whole, block by block), `Assembled` (vectorized sparse problem).
3. Each algorithm implements `solve_joint(prob, f, alg; ...)` in `solvers/ir.jl`, `map.jl`, `elementwise.jl`. New algorithms/formulations plug in there; the strategy layer is generic.

**Linear algebra (`src/utils/`)** — `linsolve.jl` builds caches and chooses normal equations (overdetermined) vs Woodbury (underdetermined) via type aliases on `DenseCache`/`DenseSystem`; `sparsesolve.jl` handles sparse operators with CHOLMOD; `spectrum.jl` the SVD/GSVD standard form used by `regparam.jl` (L-curve, GCV, Bayes, heuristic). `noise.jl` whitens with the known diagonal covariance `R`. `weights.jl` holds the IR reweighting. Posterior quantities (`precision = true`) go through `posterior.jl` (precision `Q = τn(HᴴH + LᴴDL)`, not covariance — the package stores precisions) and `uncertainty.jl`.

**Results** — `InverseSolution` holds `u`, `λ`, `hyper` (NamedTuple: τn, τs, q, per-sample convergence info…), convergence history, and optional `precision`/`posterior`.

**Plotting** — `src/visualization/plots.jl` only declares `picardplot`/`picardplot!` with docstrings; the implementation lives in the weak-dep extension `ext/SourceEstimationMakieExt.jl`. `__init__` registers an error hint for calls made without Makie loaded.

## Conventions

- Docstrings follow a fixed layout: signature, prose, then `**Inputs**` / `**Outputs**` lists of the form ``- `name` - `Type`: description``. `docs/_lib/make_api.jl` parses them into `docs/reference/api.typ`; a new exported symbol must also be added to its `SECTIONS` list. Never edit `api.typ` by hand.
- Type stability matters (README advertises DispatchDoctor): prefer dispatch on singleton types over runtime branches.
- Internal functions are tested through `SourceEstimation.<name>`; tests use a synthetic simply supported beam FRF (`beam_frf`) and compare to closed forms where possible.

## Documentation site (`docs/`)

Typst pages (`.typ`) with executed Julia chunks; `docs/Project.toml` dev-links SourceEstimation (`path = ".."`) and StructuralVibration.jl (local path) for synthetic data. Every page includes `_lib/setup.jl` in a hidden chunk (helpers such as `typst_table`, `grid`, `relerr`). Typst's HTML export ignores some layout attributes, so alignment/styling is done with CSS classes in `docs/theme/css/sourceestimation.css`. `docs/README.md` describes the layout. `research/` holds design notes (git-ignored).
