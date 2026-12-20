# Optimized pinned crack energy increases strictly with the AT2 length, but the preferred layer can switch

Research note, author checked, not peer reviewed. The **one-dimensional damage-only** AT2 model is the same as in the [single-length inverse note](../single-length-pinned-crack-inverse/README.md); no claim about elastic stability, initiation, growth, or actual fracture experiments. The variational pin location is free within one period, but the damage profile is still constrained to attain one there.

Let the supplied coefficient a be positive bounded and measurable with period one, and let E_λ(s) be the pinned energy. Define M(λ)=min_s E_λ(s). Then M(λ) is strictly increasing in λ>0 unless a is constant almost everywhere, in which case it is constant. Its limits are
```
M(0+) = ess inf a,
M(∞) = sqrt(〈a〉/〈a^(-1)〉).
```
Monotonicity is for the **global minimum**, not for a prescribed pin. In a binary layered example, the layer containing all global minimizing pins changes as λ grows, even though the optimal energy increases. The proof gives an exact sensitivity identity in which the relevant quantity is the normalized full periodic pin-energy profile.

## Sensitivity from two decaying branches

Fix λ and pin s; write E_*=E_λ(s), and let u_L,u_R be the positive left/right-decaying branches normalized by u_L(s)=u_R(s)=1. These solve the first-order system of the inverse note, with impedances z_L=λa u_L'/u_L and z_R=−λa u_R'/u_R. The Wronskian is constant, so on the **whole line** u_L u_R=E_*/E_λ(x). Define the intrinsic coordinate
```
θ(x)=(1/2) log(u_L/u_R),
θ'=E_λ(x)/(λ a(x))>0,     θ(s)=0.
```
It maps the line onto the line by uniform lower and upper bounds on a and E. Write E(θ) for E_λ as a function of this coordinate. The identities from the inverse note give
```
E_θ'=−(z_L−z_R),  z_R=E+E_θ'/2,  z_L=E−E_θ'/2,
u_R²=e^(−2θ)E_*/E,   u_L²=e^(2θ)E_*/E .
```
Define L_+(r)=log(E(r)/E_*) and L_−(r)=log(E(−r)/E_*), r≥0. The two functions are bounded, Lipschitz, and vanish at r=0.

At fixed s the derivative in λ is obtained from the minimizing profile: differentiate λ u'^2+λ^(−1)u² at that profile (coercive strict convexity, or the smooth monodromy expression, ensures the derivative). On the two half-lines multiply the derivative of the integrand by λ and use the Riccati identities to rewrite it as z_R' u_R² and −z_L' u_L², respectively. Integrating by parts,
```
2 λ ∂_λ E_* = −2E_* + ∫_s^∞ z_R (−d u_R²) + ∫_(−∞)^s z_L d u_L² .
```
There is no boundary term at infinity since the decaying branch vanishes there and the impedances are bounded. After the θ changes of variable, the respective integrals equal
```
2 E_* ∫_0^∞ e^(−2r) (1+L_±'(r)/2)² dr .
```
Thus exactly, for any pin,
```
λ ∂_λ log(E_λ(s))
 = ∑_(±) ∫_0^∞ e^(−2r) [ 2 L_±(r) + (1/4)|L_±'(r)|² ] dr .
```
In the expansion we used ∫e^(−2r) L_±'(r) =2∫e^(−2r)L_±(r), since L_±(0)=0 and the upper boundary term vanishes. All operations are valid for measurable a: the branches' fluxes and impedances are absolutely continuous, θ and its inverse are locally Lipschitz, and the stated derivatives hold almost everywhere.

At a globally minimizing pin L_± are nonnegative, so the derivative is nonnegative and is strictly positive if the curve E_λ is nonconstant. The inverse note shows that a constant pin curve forces a to be constant almost everywhere. The joint pin dependence and the λ derivative are continuous on each λ compact subinterval by the absolutely continuous first-order transfer and its λ derivative (the monodromy is differentiable by uniformly convergent ordered integrals, with continuous variation of the starting point). Hence the minimum is locally Lipschitz; at any differentiability point its derivative equals the derivative at any active pin by comparing on each side with that fixed pin. A locally Lipschitz minimum with strictly positive derivative almost everywhere on every interval is strictly increasing on it. This also allows changes of minimizing pin without breaking the conclusion.

The lower endpoint follows because E_λ≥ess inf a, and the homogeneous exponential test centered at a Lebesgue point nearer to the essential infimum has energy tending to a(s) as λ→0 (a normalized exponential approximate identity). The upper endpoint follows uniformly in s by the small-generator Floquet expansion in the inverse note, now applying ε=1/λ to the fixed unit period.

## A minimizing-layer switch with rational input and certified intervals

Take the successive layer values (1,10,1,10,1,10), with lengths (3/25,7/25,1/5,1/5,4/25,1/25), in that cyclic order. The following intervals are strict for the **minimum over each closed weak layer**:
 
| λ | weak layer 1 | weak layer 2 | weak layer 3 |
|---|---:|---:|---:|
| 9/100 | (1.48,1.49) | (1.19,1.20) | (1.28,1.29) |
| 1 | (3.07,3.08) | (3.13,3.14) | (3.00,3.01) |

To see that candidates in strong interiors or at interfaces cannot undo the switch, use d=z_L−z_R and E'=−d E/(λ a). In a nonconstant binary periodic medium both impedances lie strictly between the two local weights (compare their minimizing half-line energies against the two constant coefficients and use positivity of the profile on intervals with strict contrast). Thus d is strictly increasing inside the strong material and strictly decreasing inside the weak material, by its Riccati derivative. A strong interior stationary pin is a strict maximum, not a minimum. At a binary interface the sign of the one-sided E' agrees up to the positive factor 1/a unless d=0; if d=0 the adjacent strong/weak monotonicities leave d of the same strict sign on both sides, so the interface is not an extremum either. Therefore the global minimum is indeed in the second weak layer at λ=9/100 and in the third at λ=1.

The replay uses the monodromy trace identity and a search-free interval calculation for every weak-layer minimum. If P is the transfer at the layer's left end, then P_s is its conjugate by the constant layer propagation. Its p_12 component is `A+B cosh(2x/λ)+C sinh(2x/λ)` with `A=(P12+P21/a²)/2`, `B=(P12−P21/a²)/2`, `C=(P22−P11)/(2a)`. The two endpoints and a possible interior maximum (value `A−sqrt(B²−C²)` when B<0 and 0<−C/B<tanh(2L/λ)) suffice. The code encloses exponentials by rational Taylor tails and square roots by rational intervals, and certifies the strict table by interval arithmetic. Run `python3 check.py | cmp - replay.txt`.

## Limits of the conclusion

The location change is caused by an interaction among several layers as the variational damage profile width is changed. The regularization length is not a tunable laboratory load in this result. The theorem does not say that the instantaneous rate at a fixed pin is positive, that actual observed fracture toughness is monotone, or that the result extends to multidimensional or elastic coupled fracture models. For forward AT2 heterogeneous-interface context see the sources in the inverse note.
