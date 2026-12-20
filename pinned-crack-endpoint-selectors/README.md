# Endpoint crack energies and pin-location selection at very small and very large AT2 lengths

Research note, author checked, not peer reviewed. The same registered one-dimensional pinned damage-only AT2 model is used as in the [inverse result](../single-length-pinned-crack-inverse/README.md) and [monotonicity theorem](../pinned-crack-length-monotonicity/README.md). This gives asymptotic coefficients and design selectors, not experimental toughness or a general fracture-path result.

## Short lengths: smooth minima and their curvature

If positive periodic a is C², then uniformly in the pin s,
```
E_λ(s) = a(s) + λ² [ a''(s)/4 − a'(s)²/(8a(s)) ] + o(λ²),     λ↓0.
```
Accordingly with m=min a and k_min=min_{a(s)=m} a''(s), the best energy is m+(k_min/4)λ²+o(λ²). Every subsequential limit of optimal pins lies among the minima of a having that smallest curvature. The limit says nothing when several share the same next coefficient or the minimum is flat enough for higher-order effects.

**Proof.** Center and scale x=s+λ y. Write a_0=a(s), a_1=a'(s), and use the half-line normalization inherited from u(0)=1. For the constant a_0 problem its unique profile is u_0=e^(−|y|). The minimizing first-order correction at the trace-zero variations is λ w with
```
w(y)=−(a_1/(2a_0)) y e^(−|y|).
```
Indeed for trace-zero v the derivative of the stationarity equation is
```
a_0 ∫(w'v'+wv) = −a_1∫y(u_0'v'+u_0 v) = a_1∫u_0'v,
```
and the stated w solves −w''+w=(a_1/a_0)u_0' on the two sides. There are no pin terms because v has zero trace. The residual of u_0+λw in the true variational equation has H¹-dual norm O(λ²), uniformly in s: substitute the constant term and the first derivative just canceled, bound the remaining coefficient Taylor terms by C λ² y², and use the exponential decay of u_0,w and their derivatives. Coercivity makes its H¹ error from the true minimizer O(λ²). The energy error is O(λ⁴), since both have the same trace and the true variation vanishes.

For u_0 the energy expansion is `a(s)+λ² a''(s)/4+o(λ²)`: odd terms vanish and ∫ y² e^(−2|y|)=1/2. The Taylor remainder is uniform by periodic continuity of a'' and exponential domination. Adding λw changes the energy by `−(λ²/2) a_0 ∫(|w'|²+w²)+O(λ³)`. The stationarity identity and ∫ |y|e^(−2|y|)=1/2 give the norm a_0∫(|w'|²+w²)=a_1²/(4a_0), yielding the coefficient. For the optimizer statement a(s_λ)→m by uniform convergence; compare its expansion against any minimum of a, use a'(s)=0 there, and apply compactness and continuity to the λ² coefficients.

## Long lengths: resistance-coordinate selection and a strictly nonzero correction

No smoothness is needed for this endpoint. Set `B=∫_0^1 a(x)^(-1)dx`, introduce the normalized resistance coordinate y(x)=B^(-1)∫_0^x a(t)^(-1)dt, and write `ã=a∘x(y)`, periodically. Let
```
a_e = sqrt(〈ã²〉_y) = sqrt(〈a〉_x/B),      β=B/λ .
```
Use y-averages for the following primitives. Let w be the unique mean-zero periodic primitive of `ã²−a_e²`, and v be the periodic solution of
```
v' = −2 a_e w,        〈v〉 = −〈w²〉/(2a_e).
```
Then uniformly in s,
```
E_λ(s) = a_e + (B/λ)² v(y(s)) + O(λ^(−4)),    λ→∞.
```
In particular every limiting preferred pin minimizes v in resistance coordinate. For nonconstant a, w is not identically zero and min v≤〈v〉<0, proving a strictly nonzero λ^(−2) gap below the homogenized energy. This selector is not simply the widest or weakest interval; it depends on the entire period twice through integration.

**Proof.** In the resistance coordinate the left-decaying impedance obeys z'=β(ã²−z²). Write z=c+φ with 〈φ〉=0. Periodicity requires `c=sqrt(a_e²−〈φ²〉)` on the positive branch. Solve
```
φ=β P(ã²−(c+φ)²),
```
where P is the bounded zero-mean periodic primitive acting on mean-zero functions. For β sufficiently small this fixed point near zero in L∞ is analytic in signed β (the nonlinear expression is analytic near φ=0 and the derivative of the fixed-point residual there at β=0 is identity). One may equivalently use a uniform contraction on a small complex ball to obtain analytic dependence. It yields a positive periodic z for small real β. Reconstruction of the branch by integrating its logarithmic derivative shows it is the minimizing left-decaying impedance for β>0; the analogous reversed sign equation gives the right-decaying impedance via β↦−β. At order β the derivative equation gives w; at order β² it gives v' and the mean constraint above. Their even average yields E, cancels all odd coefficients and proves the uniform O(β⁴) remainder. Since y is a bi-Lipschitz correspondence of circles, uniform approximation gives the limit-location statement by the minimum comparison.

## Example and verification

For a square layered cell with x-widths 1/2 at a=1 and a=4, B=5/8, a_e=2, and the weak layer has resistance-coordinate width 4/5. Here w is a mean-zero sawtooth with extrema ±6/5; 〈w²〉=12/25 and min v=−3/5 at the weak center, giving
```
M(λ)=2−15/(64 λ²)+O(λ^(−4)).
```
Run `python3 check.py | cmp - replay.txt`. The replay checks the exact rational coefficients and the transfer-matrix approach to them. It does not assert that the pinned damage cost represents the full macroscopic fracture load. Source and convention notes from the preceding two stationarity results apply.
