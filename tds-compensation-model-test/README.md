# Testing a desorption compensation law without assuming it

Author self-check; no experiment, no raw-data fit or peer review. Motivated by the fixed compensation parametrization of [Hammer et al. (2025), Fig. 7](https://doi.org/10.1038/s41529-025-00718-z). The [three-isotherm companion](../tds-compensation-three-isotherms/README.md) derives exact parameter recovery *assuming* a log-linear law. Here that assumption itself is testable despite the [joint nonuniqueness of finitely many separate isotherms](../tds-joint-hold-identification/README.md). Kinetics, population preparation, ideal isothermal histories and positive bounded rate support are as in those notes.

## Three-isotherm linear diagnostic is exact and necessary in number

For arbitrary bounded joint (E,X=log A), an exact isothermal curve at reciprocal temperature β gives the law of L_β=X−βE. Its mean and variance satisfy
    m(β)=μ_X−β μ_E,
    v(β)=Var(X)−2β Cov(X,E)+β² Var(E).
Three distinct β values determine the first two joint moments; for Var(E)>0 put
    a=Cov(E,X)/Var(E),    b=μ_X−aμ_E,
    R=Var(X)−Cov(E,X)²/Var(E).
Then R=min_{a',b'} E[(X−a'E−b')²]. An exact log-linear law holds if and only if R=0. The result does not identify arbitrary dependence or the conditional distribution of prefactor; it identifies precisely the squared vertical discrepancy from the best graph. If Var(E)=0 the correct linear-graph test is whether Var(X)=0; the coefficients themselves do not have a separate meaning in that case.

Two curves cannot generally decide the hypothesis, even when they are perfect. Use β₁=3,β₂=1 and the exact graph-population a=7/3,b=0,E=2±3/10 (equal weights) from the companion. Under a comparison population take the two same marginal log-rate variables independently, and map back by E=(L₂−L₁)/2, X=L₁+3E. All four energies remain positive (the gap between the means is 4 and maximal excursion of the difference is 0.6). Both preparations give exactly the same respective isothermal curves. The first is on one compensation line; the second has positive residual because both independent nonconstant marginals give a positive definite covariance before the invertible linear transform. Hence three isotherms are sharp for this diagnostic in the unrestricted positive-variance model.

## Useful consequence even when the line is false

Fit a,b as above, choose β≠a and let E_proxy=(L_β−b)/(a−β) using just that marginal. On the true population this differs from E by (X−aE−b)/(a−β). Coupling gives
    W₂(law(E_proxy),law(E)) ≤ √R/|a−β|.
If a known compact admissible interval for E is enforced, nearest projection of the proxy to it cannot increase the bound. Similarly the vertical graph replacement (E,aE+b) moves the joint law in W₂ by at most √R. This controls a specific approximation without claiming that full trap populations or support boundaries have been identified. Choose a β far from a rather than trying to infer E from a nearly isokinetic branch. With bounded errors and a positive lower variance condition number, intervals for the first two moments (e.g. the integral/finite-time bounds in the companion) propagate via these explicit formulas. A positive lower endpoint for R falsifies the line *in this kinetic model*. An interval including zero is inconclusive about exactness, while an upper endpoint still bounds the proxy error. Close temperatures and uncertain calibration must enter the variance-interpolation error budget.

## Polynomial compensation extension

For a positive integer d the tests generalize: any 2d+1 distinct exact isotherms determine all mixed moments E[E^i X^j] with i+j≤2d, by taking moments E[(X−βE)^k] as polynomials of degree ≤k in β for 0≤k≤2d and interpolating. These moments give the best degree-d least-squares fit P(E) to X and its minimized residual; the Gram matrix of 1,E,…,E^d is positive definite if the energy support contains at least d+1 points. If singular, restrict to its range; the polynomial's coefficients need not be unique but the fitted value on the support and residual still are. Zero residual exactly tests X=P(E) almost surely. The 2d+1 figure is sufficient; optimality is asserted only for d=1. On any known energy interval where G(E)=P(E)−βE is one-to-one with derivative bounded in absolute value below by h>0, one marginal supplies proxy G⁻¹(L_β) after clipping to the image of G and gives W₂≤√R_d/h as above. This does not apply across multiple branches of G or where the derivative is near zero. If there is a physical bound on energies but a diffuse approximation is desired, choose the measurement β based on that full interval, not just a fitted mean.

## Reproduce
python3 check.py. The exact finite example tests shared marginals, covariance falsification, mixed-moment interpolation through degree four, and the deterministic graph residual.
