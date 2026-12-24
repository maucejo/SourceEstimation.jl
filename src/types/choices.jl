# Regularization parameter choice rules ------------------------------------------------

"""
    ParameterChoice

Rule for choosing a regularization parameter:

* from the data only: [`LCurve`](@ref), [`GCV`](@ref), [`BayesEstimator`](@ref), [`UCurve`](@ref), [`Reginska`](@ref), [`BayesianLCurve`](@ref);
* from the known noise covariance `R`: [`Discrepancy`](@ref), [`UPRE`](@ref);
* from prior knowledge on the solution: [`SCurve`](@ref);
* initialization only: [`Heuristic`](@ref), [`LambdaMax`](@ref).
"""
abstract type ParameterChoice end

"""
    LCurve()

L-curve principle (Hansen & O'Leary, SIAM J. Sci. Comput. 1993): the parameter at the corner of the L-curve `(log ‖y - Hu‖, log ‖Lu‖)`, i.e. maximizing its signed curvature (positive at the corner). The selected solution does not depend on the units of `y` and `H`.

Default rule of [`Additive`](@ref), and of the initial solution of [`Bayesian`](@ref) problems solved by [`MAP`](@ref) (except for sparse operators, for which the SVD is not available).

**Example**
```julia
sol = solve(prob, Additive(Lq(2.0); λ = LCurve())) # λ of the Tikhonov solution
sol = solve(prob, Multiplicative(Lq(1.0)); init = LCurve()) # initial Tikhonov solution of the IR algorithm
```

**References**
- P. C. Hansen, D. P. O'Leary. The use of the L-curve in the regularization of discrete ill-posed problems. *SIAM Journal on Scientific Computing*, 14(6):1487–1503, 1993. [doi:10.1137/0914086](https://doi.org/10.1137/0914086)
"""
struct LCurve <: ParameterChoice end

"""
    GCV()

Generalized Cross Validation (Golub, Heath & Wahba, Technometrics 1979).

**Example**
```julia
sol = solve(prob, Additive(Lq(2.0); λ = GCV()))
sol.λ
```

**References**
- G. H. Golub, M. Heath, G. Wahba. Generalized cross-validation as a method for choosing a good ridge parameter. *Technometrics*, 21(2):215–223, 1979. [doi:10.1080/00401706.1979.10489751](https://doi.org/10.1080/00401706.1979.10489751)
"""
struct GCV <: ParameterChoice end

"""
    BayesEstimator()

Bayesian estimator: the parameter maximizing the marginal posterior of the regularization parameter (minimum of the functional `J_MAP`, Pereira et al., Appl. Acoust. 2015).

**Example**
```julia
sol = solve(prob, Additive(Lq(2.0); λ = BayesEstimator()))
sol.λ
```

**References**
- A. Pereira, J. Antoni, Q. Leclère. Empirical Bayesian regularization of the inverse acoustic problem. *Applied Acoustics*, 97:11–29, 2015. [doi:10.1016/j.apacoust.2015.03.008](https://doi.org/10.1016/j.apacoust.2015.03.008)
"""
struct BayesEstimator <: ParameterChoice end

"""
    Discrepancy(; τ = 1.0)

Morozov discrepancy principle: the largest parameter for which the residual does not exceed the noise level, `‖y - Hu‖² ≤ τ² E‖n‖²` (Bauer & Lukas, Math. Comput. Simul. 2011). The noise covariance must be given by the keyword `R` of [`solve`](@ref): for the whitened data, the condition is `‖y - Hu‖²_{R⁻¹} ≤ τ² m`, `m` being the number of data.

The solution is sensitive to an underestimated noise level: `τ > 1` gives a safety margin. If the bound cannot be reached (residual larger than the bound for any parameter, or data below the noise level), `solve` displays a warning and `sol.hyper.rule_satisfied` is `false`.

**Inputs**
- `τ` - `Real`: safety factor on the noise level (1: expected norm of the noise)

**Example**
```julia
sol = solve(prob, Additive(Lq(2.0); λ = Discrepancy()); R = σ² * I)
sol = solve(prob, Additive(Lq(1.0); λ = Discrepancy(τ = 1.1)); R = σ² * I)
```

**References**
- F. Bauer, M. A. Lukas. Comparing parameter choice methods for regularization of ill-posed problems. *Mathematics and Computers in Simulation*, 81(9):1795–1841, 2011. [doi:10.1016/j.matcom.2011.01.016](https://doi.org/10.1016/j.matcom.2011.01.016)
"""
struct Discrepancy <: ParameterChoice
    τ::Float64
    σ2::Float64   # variance of the whitened noise: 1, except in the normalized units of the Bayesian solvers
end
function Discrepancy(; τ::Real = 1.0)
    τ > 0 || throw(ArgumentError("the safety factor τ must be positive"))
    return Discrepancy(τ, 1.0)
end

"""
    UPRE()

Unbiased Predictive Risk Estimator: the parameter minimizing an unbiased estimate of the predictive risk `E‖H(u - u_true)‖² / m` (Lin & Wohlberg, SSIAI 2008). The noise covariance must be given by the keyword `R` of [`solve`](@ref).

**Example**
```julia
sol = solve(prob, Additive(Lq(2.0); λ = UPRE()); R = σ² * I)
```

**References**
- Y. Lin, B. Wohlberg. Application of the UPRE method to optimal parameter selection for large scale regularization problems. *IEEE Southwest Symposium on Image Analysis and Interpretation*, 89–92, 2008. [doi:10.1109/SSIAI.2008.4512292](https://doi.org/10.1109/SSIAI.2008.4512292)
"""
struct UPRE <: ParameterChoice
    σ2::Float64   # variance of the whitened noise: 1, except in the normalized units of the Bayesian solvers
end
UPRE() = UPRE(1.0)

"""
    UCurve()

U-curve (Krawczyk-Stańdo & Rudnicki, Int. J. Appl. Math. Comput. Sci. 2007): the parameter at the interior minimum of `U(λ) = 1/‖y - Hu‖² + 1/(γ₁² ‖Lu‖²)`, `γ₁` being the largest (generalized) singular value of `(H, L)`. The factor `γ₁²` amounts to normalizing `H`: the selected solution does not depend on the units of `y` and `H`. The original paper uses the curvature of `U` near its left vertical branch, which depends on the scale of the plot; the minimum is more stable. The rule tends to over-regularize, especially at low noise levels: prefer another rule in that case.

If `U` has no interior minimum, the parameter of [`LCurve`](@ref) is used, `solve` displays a warning and `sol.hyper.rule_satisfied` is `false`.

**Example**
```julia
sol = solve(prob, Additive(Lq(2.0); λ = UCurve()))
```

**References**
- D. Krawczyk-Stańdo, M. Rudnicki. Regularization parameter selection in discrete ill-posed problems — the use of the U-curve. *International Journal of Applied Mathematics and Computer Science*, 17(2):157–164, 2007. [doi:10.2478/v10006-007-0014-3](https://doi.org/10.2478/v10006-007-0014-3)
"""
struct UCurve <: ParameterChoice end

"""
    Reginska(; μ = 1.0)

Regińska's criterion (SIAM J. Sci. Comput. 1996): the parameter at the interior minimum of `‖y - Hu‖² ‖Lu‖^(2μ)`, i.e. the point of the L-curve in log-log scale whose tangent has slope `-1/μ`. At the minimum, `λ = μ ‖y - Hu‖² / ‖Lu‖²`: with `μ = 1` and quadratic terms, it is a fixed point of the [`Multiplicative`](@ref) formulation.

If the criterion has no interior minimum, the parameter of [`LCurve`](@ref) is used, `solve` displays a warning and `sol.hyper.rule_satisfied` is `false`.

**Inputs**
- `μ` - `Real`: exponent, the regularization increases with `μ`

**Example**
```julia
sol = solve(prob, Additive(Lq(2.0); λ = Reginska()))
sol = solve(prob, Additive(Lq(2.0); λ = Reginska(μ = 0.5)))
```

**References**
- T. Regińska. A regularization parameter in discrete ill-posed problems. *SIAM Journal on Scientific Computing*, 17(3):740–749, 1996. [doi:10.1137/S1064827593252672](https://doi.org/10.1137/S1064827593252672)
"""
struct Reginska <: ParameterChoice
    μ::Float64
    function Reginska(μ::Real)
        μ > 0 || throw(ArgumentError("the exponent μ must be positive"))
        return new(μ)
    end
end
Reginska(; μ::Real = 1.0) = Reginska(μ)

# Bayesian L-curve: criteria and hyperpriors ------------------------------------------------

"""
    LCurveCriterion

Criterion locating the corner of the Bayesian L-curve ([`BayesianLCurve`](@ref)): [`MarginalMAP`](@ref), [`MaximumCurvature`](@ref), [`MinimumSpeed`](@ref) or [`MaximumAngularSpeed`](@ref).
"""
abstract type LCurveCriterion end

"""
    MarginalMAP()

Interior minimum of the sum `J₁ = ζ + η` of the two branches of the Bayesian L-curve: most probable solution, the noise and prior precisions being integrated out (Antoni et al., 2023, Eq. (26)). It is the point of the curve whose tangent has slope -1. Default and smoothest criterion of [`BayesianLCurve`](@ref).

**Example**
```julia
sol = solve(prob, Additive(Lq(2.0); λ = BayesianLCurve(criterion = MarginalMAP())))
```
"""
struct MarginalMAP <: LCurveCriterion end

"""
    MaximumCurvature()

Maximum of the signed curvature `κ` of the Bayesian L-curve (Antoni et al., 2023, Eq. (6)).

**Example**
```julia
sol = solve(prob, Additive(Lq(2.0); λ = BayesianLCurve(criterion = MaximumCurvature())))
```
"""
struct MaximumCurvature <: LCurveCriterion end

"""
    MinimumSpeed()

Interior minimum of the squared speed `J₂ = ζ′² + η′²` on the Bayesian L-curve, the curve parameter being `log λ` (Antoni et al., 2023, Eq. (48)): the solution is then the least sensitive to `λ`.

**Example**
```julia
sol = solve(prob, Additive(Lq(2.0); λ = BayesianLCurve(criterion = MinimumSpeed())))
```
"""
struct MinimumSpeed <: LCurveCriterion end

"""
    MaximumAngularSpeed()

Maximum of the angular speed `J₃ = (ζ′η″ - ζ″η′) / (ζ′² + η′²)` of the normal to the Bayesian L-curve, the curve parameter being `log λ` (Antoni et al., 2023, Eq. (52)): the parameter is then the least sensitive to the relative weight of the two branches.

**Example**
```julia
sol = solve(prob, Additive(Lq(2.0); λ = BayesianLCurve(criterion = MaximumAngularSpeed())))
```
"""
struct MaximumAngularSpeed <: LCurveCriterion end

"""
    PrecisionPrior

Hyperprior of the noise and prior precisions `(τn, τs)` defining the shape of the Bayesian L-curve ([`BayesianLCurve`](@ref)): [`GammaPrior`](@ref), [`InverseGammaPrior`](@ref) or [`SquareRootPrior`](@ref). Its parameters are given in normalized units, for data with a unit mean square and an operator whose largest (generalized) singular value is 1: the selected solution does not depend on the units of the problem.
"""
abstract type PrecisionPrior end

"""
    GammaPrior(; αn = 0, βn = 0, αs = 0, βs = 0)

Gamma hyperpriors `p(τ) ∝ τ^(α-1) exp(-βτ)` of the precisions of the Bayesian L-curve (Antoni et al., 2023, Eq. (55)). The default values give Jeffreys hyperprior `p(τ) ∝ 1/τ`, for which the L-curve is in log-log scale. The rates `βn`, `βs` avoid the divergence of the branches for a vanishing residual or solution: for a low noise level, increasing `βn` prevents the regularization parameter from collapsing.

**Inputs**
- `αn`, `βn` - `Real`: shape and rate of the noise precision (normalized units: `βn` is relative to the mean square of the data)
- `αs`, `βs` - `Real`: shape and rate of the prior precision (normalized units)

**Example**
```julia
rule = BayesianLCurve(prior = GammaPrior(βn = 1e-3))
```
"""
struct GammaPrior <: PrecisionPrior
    αn::Float64
    βn::Float64
    αs::Float64
    βs::Float64
end
function GammaPrior(; αn::Real = 0, βn::Real = 0, αs::Real = 0, βs::Real = 0)
    all(>=(0), (αn, βn, αs, βs)) || throw(ArgumentError("the parameters of the Gamma hyperpriors must be nonnegative"))
    return GammaPrior(αn, βn, αs, βs)
end

"""
    InverseGammaPrior(; αn = 0.1, βn = 1e-10, αs = 0.1, βs = 1e-10)

Inverse Gamma hyperpriors `p(τ) ∝ τ^(-α-1) exp(-β/τ)` of the precisions of the Bayesian L-curve (Antoni et al., 2023, Eq. (64)).

**Inputs**
- `αn`, `βn` - `Real`: shape and rate of the noise precision (normalized units)
- `αs`, `βs` - `Real`: shape and rate of the prior precision (normalized units)

**Example**
```julia
rule = BayesianLCurve(prior = InverseGammaPrior())
```
"""
struct InverseGammaPrior <: PrecisionPrior
    αn::Float64
    βn::Float64
    αs::Float64
    βs::Float64
end
function InverseGammaPrior(; αn::Real = 0.1, βn::Real = 1e-10, αs::Real = 0.1, βs::Real = 1e-10)
    all(>(0), (αn, βn, αs, βs)) || throw(ArgumentError("the parameters of the inverse Gamma hyperpriors must be positive"))
    return InverseGammaPrior(αn, βn, αs, βs)
end

"""
    SquareRootPrior(; τn, τs)

Square-root L-curve `(√(m τn) ‖y - Hu‖, √(K τs) ‖Lu‖)`: inverse Gamma hyperpriors built from guess values of the precisions (Antoni et al., 2023, Eq. (66)). The result only depends on the ratio `τs / τn`. The iterative update of the guess values proposed in the paper (Eq. (68)) has the same fixed point as the default [`GammaPrior`](@ref) with [`MarginalMAP`](@ref).

**Inputs**
- `τn` - `Real`: guess value of the noise precision (normalized units: signal-to-noise power ratio)
- `τs` - `Real`: guess value of the prior precision (normalized units)

**Example**
```julia
rule = BayesianLCurve(prior = SquareRootPrior(τn = 400, τs = 1))   # signal-to-noise ratio of 26 dB
```
"""
struct SquareRootPrior <: PrecisionPrior
    τn::Float64
    τs::Float64
    function SquareRootPrior(; τn::Real, τs::Real)
        τn > 0 && τs > 0 || throw(ArgumentError("the guess values of the precisions must be positive"))
        return new(τn, τs)
    end
end

"""
    BayesianLCurve(; criterion = MarginalMAP(), prior = GammaPrior())

Bayesian L-curve (Antoni, Idier & Bourguignon, Inverse Problems 2023). The noise and prior precisions are integrated out with the hyperpriors `prior`: the negative logarithms of the marginal likelihood and of the marginal prior are the two branches `(ζ, η)` of an L-curve, which takes the number of data `m` and the number of regularized components `K` (rank of `L`) into account. Its corner is located by `criterion`.

With the default options, the parameter is the interior minimum of `m log ‖y - Hu‖² + K log ‖Lu‖²`, i.e. [`Reginska`](@ref) with `μ = K / m`. For non-quadratic terms, the L-curve is that of the weighted quadratic problem solved at each iteration.

If the criterion (`MarginalMAP`, `MinimumSpeed`) has no interior minimum, the parameter of [`LCurve`](@ref) is used, `solve` displays a warning and `sol.hyper.rule_satisfied` is `false`.

**Inputs**
- `criterion` - `LCurveCriterion`: [`MarginalMAP`](@ref) (default), [`MaximumCurvature`](@ref), [`MinimumSpeed`](@ref) or [`MaximumAngularSpeed`](@ref)
- `prior` - `PrecisionPrior`: hyperpriors of the precisions, [`GammaPrior`](@ref) (default), [`InverseGammaPrior`](@ref) or [`SquareRootPrior`](@ref)

**Example**
```julia
sol = solve(prob, Additive(Lq(2.0); λ = BayesianLCurve()))
sol = solve(prob, Additive(Lq(2.0); λ = BayesianLCurve(criterion = MaximumCurvature(), prior = GammaPrior(βn = 1e-3))))
```

**References**
- J. Antoni, J. Idier, S. Bourguignon. A Bayesian interpretation of the L-curve. *Inverse Problems*, 39(6):065016, 2023. [doi:10.1088/1361-6420/accdfc](https://doi.org/10.1088/1361-6420/accdfc)
"""
struct BayesianLCurve{C<:LCurveCriterion, P<:PrecisionPrior} <: ParameterChoice
    criterion::C
    prior::P
end
BayesianLCurve(; criterion::LCurveCriterion = MarginalMAP(), prior::PrecisionPrior = GammaPrior()) = BayesianLCurve(criterion, prior)

"""
    SCurve(level)

S-curve (Kolehmainen et al., Inverse Problems 2012; Hämäläinen et al., SIAM J. Sci. Comput. 2013): the parameter for which the regularization term of the solution is equal to a level known a priori, `R(L u) = level`, e.g. `‖u‖₁` for `Lq(1.0)` and `‖u‖²` for `Lq(2.0)`. The level is estimated from a reference source, a previous reconstruction or an order of magnitude of the solution.

With [`Groups`](@ref), the level is the sum of the regularization terms. For a space–frequency problem solved frequency by frequency, the same level is used at each frequency. If the level cannot be reached, `solve` displays a warning and `sol.hyper.rule_satisfied` is `false`. This rule cannot be used as `init`.

**Inputs**
- `level` - `Real`: expected value of the regularization term

**Example**
```julia
sol = solve(prob, Additive(Lq(1.0); λ = SCurve(norm(uref, 1))))
```

**References**
- V. Kolehmainen, M. Lassas, K. Niinimäki, S. Siltanen. Sparsity-promoting Bayesian inversion. *Inverse Problems*, 28(2):025005, 2012. [doi:10.1088/0266-5611/28/2/025005](https://doi.org/10.1088/0266-5611/28/2/025005)
- K. Hämäläinen, A. Kallonen, V. Kolehmainen, M. Lassas, K. Niinimäki, S. Siltanen. Sparse tomography. *SIAM Journal on Scientific Computing*, 35(3):B644–B665, 2013. [doi:10.1137/120876277](https://doi.org/10.1137/120876277)
"""
struct SCurve <: ParameterChoice
    level::Float64
    function SCurve(level::Real)
        level > 0 || throw(ArgumentError("the level of the S-curve must be positive"))
        return new(level)
    end
end

"""
    Heuristic()

Heuristic initial value of the regularization parameter (Aucejo & De Smet, MSSP 2017): the geometric mean of the extreme admissible values derived from the (generalized) singular values of `(H, L)`. Only used to initialize iterative algorithms (`init` keyword).

**Example**
```julia
sol = solve(prob, Multiplicative(Lq(1.0)); init = Heuristic()) # default initialization
```

**References**
- M. Aucejo, O. De Smet. A multiplicative regularization for force reconstruction. *Mechanical Systems and Signal Processing*, 85:730–745, 2017. [doi:10.1016/j.ymssp.2016.09.011](https://doi.org/10.1016/j.ymssp.2016.09.011)
"""
struct Heuristic <: ParameterChoice end

"""
    LambdaMax()

Initial regularization parameter `λ = ‖2 Hᴴ y‖∞` (whitened `H` and `y`): the smallest value for which the ℓ1-regularized solution of a complex problem is zero, i.e. twice the smallest one for real data (convention of [`Additive`](@ref)) (Kim et al., IEEE 2007). Only used to initialize iterative algorithms (`init` keyword); default initialization of `Bayesian(ARD())`.

**Example**
```julia
sol = solve(InverseProblem(Hs, Y), Multiplicative(Lpq(2, 0.5)); init = LambdaMax())
```

**References**
- S.-J. Kim, K. Koh, M. Lustig, S. Boyd, D. Gorinevsky. An interior-point method for large-scale ℓ1-regularized least squares. *IEEE Journal of Selected Topics in Signal Processing*, 1(4):606–617, 2007. [doi:10.1109/JSTSP.2007.910971](https://doi.org/10.1109/JSTSP.2007.910971)
"""
struct LambdaMax <: ParameterChoice end
