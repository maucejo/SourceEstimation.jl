# Regularization parameter choice rules ------------------------------------------------

"""
    ParameterChoice

Rule for choosing a regularization parameter: [`LCurve`](@ref), [`GCV`](@ref),
[`BayesEstimator`](@ref), [`Heuristic`](@ref) (initialization only).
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

Initial regularization parameter `λ = ‖2 Hᴴ y‖∞` (whitened `H` and `y`): the smallest value for which the ℓ1-regularized solution is zero (Kim et al., IEEE 2007). Only used to initialize iterative algorithms (`init` keyword); default initialization of `Bayesian(ARD())`.

**Example**
```julia
sol = solve(InverseProblem(Hs, Y), Multiplicative(Lpq(2, 0.5)); init = LambdaMax())
```

**References**
- S.-J. Kim, K. Koh, M. Lustig, S. Boyd, D. Gorinevsky. An interior-point method for large-scale ℓ1-regularized least squares. *IEEE Journal of Selected Topics in Signal Processing*, 1(4):606–617, 2007. [doi:10.1109/JSTSP.2007.910971](https://doi.org/10.1109/JSTSP.2007.910971)
"""
struct LambdaMax <: ParameterChoice end
