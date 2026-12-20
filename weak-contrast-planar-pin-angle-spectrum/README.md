# The weak-contrast angular response identifies laminate power, not Fourier phase

Research note, author checked, not peer reviewed. This is the [periodic straight planar AT2 pin](../angular-law-planar-at2-pin/README.md), with damage-only energy and known fixed λ, not a result about the elastic propagation loads studied in [layered-fracture simulations](https://doi.org/10.1016/j.jmps.2019.06.021). The data used below are the **exact second-order weak-contrast coefficient curve**, not a single finite-contrast scan extrapolated without error.

Let a(x)=1+ε b(x), with real bounded periodic b of zero mean, r=1/λ, k_j=2πj, and signed c as in the angular note (c=1 denotes the averaged limiting oblique field, not a fixed parallel registration). Then uniformly for 0≤c≤1 and |ε|∥b∥∞<1,
```
F_ε(c)=1−ε² Σ_(j≠0) |bhat(j)|² Φ_j(c)+ R_ε(c),
Φ_j(c)= c² k_j² / [2(k_j²+2r²+2r sqrt(r²+(1−c²) k_j²))],
|R_ε(c)| ≤ |ε|³ ∥b∥∞³ / (1−|ε|∥b∥∞).
```
The exact second-order curve on any open interior angle interval uniquely determines all |bhat(j)|², but not their phases. This inversion is not uniformly stable in l¹ power distance over bounded profiles without a regularity/finite-band prior: distinct high harmonics with fixed separated power spectra have arbitrarily close full second-order curves. We make no claim that the nonlinear finite-contrast angular data determine or fail to determine the whole laminate.

## 1. Uniform variational expansion through the degenerate endpoint

Write B_c for the bilinear form of the homogeneous damage energy, normalized so that energy is one-half B_c(v,v), and B_(b,c) for inserting the signed factor b. For the affine trace space the homogeneous minimizer is v_0(y)=exp(−r|y|), with B_c(v_0,v_0)=2 and B_(b,c)(v_0,v_0)=0. For c<1 use the zero-trace H¹ Hilbert space with energy norm. At c=1 use its energy completion (the derivative term controls ∂_y+∂_x, with the same mass term). The infimum over the completion equals the H¹ infimum by definition and continuity, so it is the averaged endpoint of the preceding note, not a new boundary convention. In all cases the nonnegative pointwise quadratic forms give the operator norm bound ∥T_c∥≤∥b∥∞ for B_(b,c) relative to B_c. The functional f_c=B_(b,c)(v_0,·) has norm ≤sqrt(2)∥b∥∞. Completing the square on zero-trace perturbations gives the exact scalar
```
F_ε(c)=1−(ε²/2) <f_c,(I+ε T_c)^(-1) f_c>,
```
identifying f_c with its homogeneous Riesz vector. Comparing this resolvent against I gives the claimed uniform third-order remainder.

## 2. Fourier diagonal of the quadratic term

The positive and negative y half-strips separate since perturbations vanish at the pin. Integration on y away from the pin uses the ODE of v_0; integration in x leaves the weak forcing c b'(x)v_0'(y), with the overall homogeneous factor λ. For Fourier index j, set k=k_j and m=sqrt(r²+(1−c²)k²). Conjugating by exp(−i c k y) reduces the operator on y>0 from −∂_y²−2i c k∂_y+k²+r² to −∂_y²+m² with zero trace. Its forcing is proportional to exp(−a_* y), where a_*=r−i c k, with amplitude of modulus |c k r bhat(j)|. The normalized quadratic response integral, excluding that amplitude squared, is
```
∫_0^∞ exp(−conj(a_*) y) (exp(−a_* y)−exp(−m y))/(m²−a_*²) dy
 = 1/[2r ((m+r)²+c² k²)].
```
This follows by integrating the exponentials and canceling m−a_*; at a removable coincident exponent use the limit or zero forcing. The left half has the conjugate slope and equal norm. Multiplying by λ/2 and summing both halves gives Φ_j. One may first compute for trigonometric polynomials; at each c the contribution of b to the linear functional differs in B_c-dual norm by at most sqrt(2)∥b−b_trunc∥₂, by Cauchy–Schwarz against the homogeneous field whose pointwise energy density only depends on y. Thus the quadratic formula extends by L² approximation even without uniform convergence of Fourier polynomials. The mode calculation remains valid at c=1: after the gauge the mass r>0 persists and the half-line test functions for one Fourier mode are dense in its energy space.

## 3. Exact power inversion by isolating one square-root cusp

Put z=1−c² and η_j=r²/k_j² for j≥1; group the two real-profile harmonics into P_j=|bhat(j)|²+|bhat(−j)|². Dividing the second-order curve by c² gives the real trace of
```
H(z)=Σ_(j≥1) P_j/[2(1+2η_j+2 sqrt(η_j) sqrt(η_j+z))].
```
The square root is principal. This analytic series converges locally uniformly on the plane minus the negative real axis (in particular on the upper half-plane, where the denominators have real part ≥1); sum P_j is finite by Parseval. Agreement on any open subinterval of physically observed z∈(0,1) implies agreement by the identity theorem. For a fixed index j examine the upper boundary value at z_j=−η_j. All terms other than j are differentiable with bounded derivative in a real neighborhood of z_j on that upper boundary: finite low indices are separated, and for sufficiently high indices the root arguments stay uniformly away from zero there, giving a uniform bound and summability by P_i. The j'th term has expansion for s↓0
```
(P_j/[2(1+2η_j)]) − [P_j sqrt(η_j)/(1+2η_j)^2] sqrt(s) + O(s)
```
at z=z_j+s. Hence the coefficient of sqrt(s) in H(z_j+s+i0)−H(z_j+i0) uniquely returns P_j, even though the cusp locations accumulate at zero. Thus the ideal curve determines the power sequence, and the formula uses no assertion of numerically stable analytic continuation. For instance, cos(2πx)+cos(4πx) and cos(2πx)+sin(4πx) have equal second-order curves and are not translates or reflected translates (the first harmonic fixes the allowable shift). The gauge normalization and c=1 endpoint included in the forward formula are compatible with Φ_j(1)=k_j²/[2(k_j²+4r²)].

For instability, cos(2πNx) and cos(4πNx) have fixed l¹-separated power sequences but their second-order curves converge uniformly to the same c²/4. Indeed for each large j the formula gives sup_c |Φ_j(c)−c²/2|≤C/j. This statement needs no noise channel or instrument claim; the bounded profiles are smooth individually but their derivatives are not uniformly bounded.

## Replay

Run `python3 check.py | cmp - replay.txt`. It checks rational instances of the half-line Green integral cancellation, the endpoint formula, and the exact square-root cusp difference quotient. It is not a fitted inversion or an experimental result.
