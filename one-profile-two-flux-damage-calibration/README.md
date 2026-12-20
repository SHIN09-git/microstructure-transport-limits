# One monotone damage profile plus two boundary fluxes replaces the opposed-profile experiment

Research note, author checked, not peer reviewed. In the [known-potential static damage model](../opposed-profile-general-damage-calibration/README.md), the supported inference quantity was calibrated from two overlapping profiles with opposite slopes. Here **one** registered strictly monotone profile on a finite interval and a **flux ratio** at its two endpoints instead suffice. One absolute flux reading in addition to the ratio sets the coefficient scale; equivalently take both absolute boundary fluxes. This is a mathematical inverse protocol for a positive interior field, not an elastic fracture experiment or an implemented instrument.

Let U be increasing on I=[s,b] with m_U≤U'≤M_U, on a positive value range where G' is smooth and strictly positive. The decreasing case is reduced to this by reversing the coordinate and adjusting flux signs. The exact model is
```
(a U')'= (a/(2λ²)) G'(U)
```
with positive uniformly β-Hölder a, 0<β≤1, and unknown λ in a compact positive interval. From the complete raw profile and the endpoint flux ratio one recovers λ and the normalized weight a/∫a. With deterministic sup error δ on the full U and error O(δ) on the log flux ratio, the optimal orders are δ^(2β/(β+1)) for λ and δ^(β/(β+1)) for the relative weight (sup and L¹), on a class containing the explicit below admissible reference and its perturbations. Both lower-case endpoint profile values and both absolute fluxes can be fixed **exactly** to the reference.

## 1. Exact calibrator and the insufficiency of only one flux

Use signed flux z=λa U' (any known common multiplicative convention cancels in the ratio). With κ=1/(2λ²), 
```
(log z)' = κ G'(U)/U',
log(z(b)/z(s)) = κ K(U),       K(U)=∫_I G'(U)/U'.
```
This proves exact calibration, since K>0 and the log ratio is bounded positively away from zero under the fixed margin. It also gives a proportional to `(U')^(-1) exp(κ ∫_s^x G'(U)/U')`. One absolute z fixes the constant if the ratio is available. If only U and the single absolute z(s) are known, then for every candidate λ near a reference choose κ accordingly and set
```
a(x)= z(s) exp(κ ∫_s^x G'(U)/U') / (λ U'(x)).
```
These are exact competing coefficients and lengths with identical U and z(s), remaining admissible for an interior reference. The same is true with only the other endpoint flux by integrating backward. Thus the extra flux ratio is information, not merely a numerical convenience. The assertion uses an interval prior and does not impose an additional external periodic matching condition on a at these endpoints.

## 2. Noise upper bound

Feasible exact models with close readings have U discrepancies O(δ). Their slopes are uniformly C^β from the flux equation and prior and differ by O(δ^(β/(β+1))) by secants. The normalized weight formula gives its stated bound once calibration is estimated.

For K(U), smoothness of G' and the positive slope margin yield a Taylor expansion whose term from differences in U is O(δ), whose linear derivative term is ∫ B e' with e the profile discrepancy and B uniformly C^β, and whose quadratic remainder is O(δ^(2β/(β+1))). Extend B by reflection and mollify at scale r so ∥B−B_r∥∞≤C r^β and ∥B_r'∥₁≤C r^(β−1). Integrate the mollified term by parts, retaining its O(δ) endpoint term, and use the direct derivative bound on the remainder. Choosing r on the scale δ^(1/(β+1)) gives K discrepancy O(δ^(2β/(β+1))). Dividing by the positively bounded log flux ratio, itself accurate to O(δ), proves the calibration bound. The weight then follows from its shape formula by the direct slope bound. Any feasible exact choice is an admissible estimator.

## 3. Sharp lower examples that keep both absolute fluxes fixed

Take I=[0,1] for notation, reference U_0(x)=u_0+d x (d>0) in the permitted field range, and a reference interior κ_0>0. Choose a fixed absolute z_0>0 at the left endpoint; build the reference coefficient by §1. Set
```
U_N(x)=U_0(x)+ε h sin(2π N x)/(2π),
h=1/N, ε=c N^(−β).
```
Thus U_N at both endpoints is unchanged, U_N'=d+ε cos(2π N x)>0, and the raw profile discrepancy is O(εh). Define κ_N=κ_0 K(U_0)/K(U_N) and build a_N by the formula in §1 at this κ_N, with the same z_0 and λ_N=(2κ_N)^(-1/2). Then the exact right flux is also fixed, because κ_N K(U_N)=κ_0 K(U_0). These are genuine solution profiles; for convex G the positive segment can also be regarded as the unique Dirichlet minimizer in the relevant range. The chosen class is assumed to contain this interior family with its uniform Hölder modulus.

Let f(x)=G'(U_0(x))>0. Taylor expanding the integrand of K gives
```
K(U_N)−K(U_0)
  = (ε²/(2d³))∫_0^1 f(x)dx + O(ε³+ε² h+ε h²).
```
For clarity, the linear denominator term is −ε/d² times ∫f cos(2π N x), which is O(ε h²) by two integrations by parts (the first sine boundary term vanishes at both endpoints). The leading numerator term has factor εh times a smooth function times sin(2π N x), so is also O(εh²). The average of cos² in the quadratic denominator term is 1/2 with O(h) weak error; remaining terms satisfy the displayed bound. Thus λ_N−λ_0 is of order ε². The cumulative exponent difference in the weight formula is O(ε h+ε²) uniformly in x by one integration of the oscillatory leading terms and the O(ε²) change in κ. The slope denominator consequently gives a leading nonvanishing relative oscillation of order ε in a_N/∫a_N, in both sup and L¹, since the mean of the leading cosine against the smooth base weight is O(h) and its absolute mean stays positive. Choosing N on the required δ scale and shared midpoint curves gives the two lower rates with identical exact scalar flux readings and unchanged exact profile values at both endpoints. If the prior is too tight to admit this reference coefficient family, the lower statement is not automatic for that narrower class.

## Replay

Run `python3 check.py | cmp - replay.txt`. Exact fraction checks verify the ratio formula, preservation of the two flux constraints under the calibrator construction, and the two error exponents. It does not assert that fluxes in a real fracture can be separately isolated from other load terms.
