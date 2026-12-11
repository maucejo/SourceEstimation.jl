# Ideas

## Multi-parameter additive regularization with automatic parameter choice

Status: idea, not implemented (a first implementation was tried and reverted, see below).

### Goal

`Additive(Groups(…); λ = rule)` currently selects a single parameter, common to all the groups; one parameter per group is only possible with a fixed vector `λ`. The goal is to select one parameter `λ_g` per group with the existing rules (`LCurve`, `GCV`, `BayesEstimator`).

Guiding principle, taken from the MPMR, whose adaptive parameters are

    α_g = ‖y - H u‖² / R_g(L_g u_g)

i.e. *all* the information of the data fidelity term and *only* the information of the regularization term of group g. The rule choosing `λ_g` should therefore use the full residual `‖y - H u_λ‖` (whole `H`, whole `y`) and the penalty of group g alone.

### Retained approach (b): coordinate-wise selection, other groups regularized

At each IR iteration, for each group g, vary `λ_g` alone, the other groups keeping their current parameters `λ_h`:

    u_λ = argmin ‖y - H u‖² + Σ_{h≠g} λ_h ‖W_h^{1/2} L_h u_h‖² + λ_g ‖W_g^{1/2} L_g u_g‖²

and select `λ_g` with a criterion built on the full residual `‖y - H u_λ‖` and the group seminorm `‖W_g^{1/2} L_g u_g,λ‖`.

Advantages:

- always well posed: no unknown is left unregularized, so the criterion keeps its meaning for under-determined problems with large groups (unlike approach (a), below);
- consistent with the system actually solved: at convergence, each `λ_g` is the one the rule would choose given the others, as the MPMR parameters are computed on the joint solution;
- with a single group, the existing single-parameter rule is recovered.

Difficulties:

- **No closed-form spectral shortcut.** With one parameter, one SVD/GSVD gives the residual and the seminorm for every λ. Here, the GSVD of the pair `([H; √λ_h B_h (h≠g)], B_g)` (`B_g = W_g^{1/2} L_g`, zero outside the rows of group g) gives a "residual" that includes the penalties of the other groups, `‖y - Hu‖² + Σ_{h≠g} λ_h ‖B_h u‖²`, not the fidelity alone. `u_λ` must be reconstructed (from the GSVD vectors) for each λ of the search to evaluate `‖y - H u_λ‖`. Cost per iteration: G GSVDs of the augmented pair, plus one reconstruction per grid point.
- **Transposition of the rules:**
  - L-curve: direct, curve `(log ‖y - H u_λ‖, log ‖B_g u_λ‖)`;
  - GCV: possible, but the trace of the influence matrix `H (Hᴴ H + Σ_h λ_h B_hᴴ B_h)⁻¹ Hᴴ` has no simple form anymore and must be computed from the augmented GSVD;
  - Bayesian estimator: the closed form `J_MAP` assumes a single penalty; it must be re-derived with the other groups fixed (or approximated).
- **Coupled fixed point, convergence not guaranteed.** Sequential (Gauss–Seidel) updates depend on the order of the groups; simultaneous (Jacobi) updates may oscillate. This comes on top of the IR iterations, which already reach `maxiter` on the groups tutorial even with a single parameter.
- **Initialization.** Initial `λ_h` are needed (e.g. the common λ of the single-parameter rule); the fixed point reached may depend on them.

Suggested plan: implement (b) with `LCurve` and `GCV` first; `BayesEstimator` throws an explicit error in multi-parameter mode until its criterion is re-derived. API: `Additive(Groups(…); λ = rule, multiparameter = true)`, symmetric with `Multiplicative(…; multiparameter = true)`; a fixed vector `λ` stays accepted.

### Alternatives considered

**(a) Other groups unregularized.** Select `λ_g` on `min ‖y - Hu‖² + λ_g ‖B_g u‖²` (GSVD of `(H, B_g)`, the unknowns of the other groups in the null space, `nfree` in `spectrum`). Simplest and most literal transposition of `α_g`, directly implementable with the existing spectral machinery. Rejected because:

- degenerate when the unknowns outside group g can explain the data (their number ≥ `n_y`): the residual vanishes whatever `λ_g`, the L-curve has no corner, the GCV denominator `(m - nfree - Σ fᵢ)²` vanishes or becomes negative — the typical situation of under-determined problems;
- `λ_g` is chosen for a problem other than the one solved: the free groups absorb part of the noise, the rule sees a smaller residual and tends to underestimate `λ_g` (GCV partly corrects through `nfree`, L-curve and Bayes do not);
- one GSVD of the full problem per group and per iteration (no SVD shortcut even for `L = I`).

**Subproblem per group (implemented, then reverted).** Rule applied to `min ‖y_g - H_g u_g‖² + λ_g ‖W_g^{1/2} L_g u_g‖²`, with `y_g = y - Σ_{h≠g} H_h u_h` and `H_g` the columns of the group. Does not use the full data fidelity. On the groups tutorial (beam, 40 measurements, groups of 18 and 13 points, SNR 30 dB), relative errors single / multi-parameter: GCV 6.0 % / 5.6 %, L-curve 16.3 % / 51.3 %, Bayes 27.9 % / 72.9 % — the small, well-posed subproblems make L-curve and Bayes unreliable.

**Balancing of the group penalties (implemented, then reverted).** `λ_g = μ ρ_g` with `ρ_g = Σ_h R_h / (G R_g)` (so that `λ_g R_g` is the same for all the groups, as `α_g R_g = ‖y - Hu‖²` in the MPMR), the common level `μ` being selected by the rule on the whole problem with the weights of each group scaled by `ρ_g`. Stable (GCV 6.0 % / 6.0 %, L-curve 16.3 % / 19.4 %, Bayes 27.9 % / 29.5 % on the same problem), but the rule only selects one level: `λ_g` is not chosen from the information of group g. Risk of collapse: a group whose penalty becomes small gets a large `λ_g`, which drives it further to zero (same mechanism as the MPMR).

### Related observation

On an ill-conditioned problem (beam FRF, 40 × 30, groups `1:15 => Lq(1.0)`, `16:30 => Lq(2.0; L = diff_operator(15, 1))`), `Multiplicative(G; multiparameter = true)` fails with a `PosDefException` in the Cholesky factorization of the normal equations. Not investigated; this code path was not modified by the experiments above.

Update (2026-12-11): the dense solves now fall back to Bunch–Kaufman / LU when the Cholesky factorization fails (see the next section). On a reconstruction of this case (beam FRF at 5000 rad/s, 40 × 30, sparse + ramp source, SNR 30 dB), the MPMR now converges (81 iterations, relative error 22 %). Probably resolved; to be confirmed on the original script.

## Numerically singular systems with the ARD prior and L ≠ I

Status: partially addressed (factorization fallback); the remaining cases are listed below.

### Problem

With `Bayesian(ARD(L = D))`, the element-wise precisions of the irrelevant components of `v = L u` grow up to `1/b = 1e18` (`HYPER_B` in `utils/bayes.jl`). For `L = I`, this only adds large entries on the diagonal of `Hᴴ H + D`, which stays positive definite. For `L ≠ I`, `Lᴴ D L` is a dense low-rank matrix of order 1e18 added to `Hᴴ H` of order 1: about 16 digits are lost and the matrix becomes numerically indefinite (condition number ≈ 1/eps). The original RVR code is not exposed: it always has `L = I` and solves with `\`.

On pure noise (`H = randn(20, 12)`, `y = randn(20)`, `L = diff_operator(12, 1)`, 100 draws):

| | Cholesky only | With fallback |
|---|---|---|
| failures of `solve` | ≈ 96 % | 3 % |
| errors with `precision = true` | — | 34 % |

On realistic data (sparse + constant source, 1 % noise), the factorization is always Cholesky and the fallback is never used.

### Implemented: factorization fallback (option 1)

`hermitian_ldiv!` (`utils/linsolve.jl`): Cholesky → Bunch–Kaufman → LU with partial pivoting for the dense solves (normal equations, Woodbury); CHOLMOD → UMFPACK LU for the sparse solves (`sparse_factor!`). No fallback for the posterior factor (`posterior_cholesky`): with a condition number ≈ 1/eps, `A⁻¹` is dominated by rounding errors (negative variances were observed with a Bunch–Kaufman factor), so `precision = true` throws an explicit error.

### Remaining cases

1. **Exactly singular system.** When all the components of `L u` are driven to zero and `L` has a null space (`diff_operator`: constants), `Hᴴ H + Lᴴ D L` is singular in Float64 and every factorization fails (3 % of the pure-noise draws). An explicit error is thrown.
2. **No posterior quantities** (precision, standard deviations, samples, credible intervals) as soon as the system is numerically indefinite (34 % of the pure-noise draws).
3. **Sparse path**: the UMFPACK fallback can also fail on an exactly singular matrix (`SingularException`, not converted into an explicit error yet).

### Possible solutions

**Option 2: bound the element-wise precisions.** Cap `τ_i` relative to the scale of the data term, e.g. `Λ_i = τ_i / τn ≤ κ ‖Hᴴ H‖` with `κ ≈ 1e10–1e12`, so that the condition number of `Hᴴ H + Lᴴ Λ L` stays well below 1/eps.

- Treats both remaining cases: the matrix stays positive definite, the Cholesky factor (and the posterior quantities) are available.
- Equivalent to a lower bound on the prior variance of the components; for `L = I`, results are unchanged in practice (the components are already zero to 1e-9 relative).
- Adds a hyperparameter (`κ`); `‖Hᴴ H‖` is cheap (diagonal maximum or `normest`). It could replace `b` as the effective regularization of the precisions, or be expressed through `b` itself (a larger, scale-aware `b` bounds `τ_i ≤ (k/2 + a - 1)/b`).
- To check: the effect on the sparsity of the estimate and on the comparison with the reference RVR implementation (test `rvr_ref`).

**Option 3: pruning (Tipping, JMLR 2001).** Remove from `L` the rows whose precision exceeds a threshold (the corresponding constraint `(L u)_i = 0` is then imposed exactly, or the component is dropped for `L = I`).

- Closest to the RVR algorithm; reduces the size of the systems as the iterations proceed (faster for sparse solutions).
- The dimension of `L u` changes during the iterations: the caches (`linear_system`, `Lt`, Woodbury workspace), the layout of `sol.λ` / `hyper.τs` and the posterior precision must handle it.
- For `L ≠ I`, imposing `(L u)_i = 0` exactly requires a constrained solve (null-space parametrization), not just removing rows.

Suggested order: option 2 first (small change, keeps the current structure), option 3 only if the performance on large sparse problems requires it.
