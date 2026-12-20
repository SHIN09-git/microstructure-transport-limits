# Sharp triangular folds change the membrane crossover from ε⁻² to ε⁻¹

Research note, author checked, not peer reviewed. For the [extruded twin-sheet membrane model](../corrugated-membrane-release-crossover/README.md), a smooth fixed corrugation has transition at λ ε²≈1. The [roughness theorem](../membrane-corrugation-roughness-threshold/README.md) leaves the finer rate open for Lipschitz folds. Here we solve the order for the triangular wave: the crossover is at **λ ε≈1**, and the high-membrane energy is order ε⁻¹, not ε⁻². This is ideal small-strain elasticity with no bending, no edge penalty, and exact sharp folds. The recovery can use exponentially small mathematical collars and is not a manufacture or finite-strain guarantee.

Take the same unit periodic cell, positive homogeneous bulk density |e|², E=e_x⊗e_x, and graphs z=ε F(x), z=1/2+ε F(x), where F(x)=x for 0≤x≤1/2 and F(x)=1−x for 1/2≤x≤1, periodically. Use tangential membrane traces on the two open faces of each graph and the common elastic bulk displacement. Convex averaging in y and removal of the uncoupled y component reduce to the x,z section. There exist constants c,C>0 independent of λ>0 and small ε>0 such that
```
c [1+min(λ,ε^(−1))] ≤ W_(ε,λ)(E) ≤ C [1+min(λ,ε^(−1))].
```
There are zero-membrane-energy admissible trials attaining the ε⁻¹ upper order in bulk.

## 1. Lower bound: a fold mismatch cannot disappear at all dyadic scales

Consider the first interface and its periodic trace components u=w_1 and v=w_3. Subtract the ambient constant displacement so their H^(1/2) trace norms are bounded by C sqrt(E_bulk), where E_bulk=∫|E+e(w)|². This follows from uniform Lipschitz shear flattening plus the standard H¹ trace bound and periodic Korn inequality; the baseline bulk energy controls the mean-zero correction. Let s(x)=F'(x)=±1 on the two open faces, and let η be the unit axial tangential strain there. The function
```
q(x)=x+u(x)+ε s(x) v(x)
```
on each open face has weak derivative (1+ε²)η, and thus H¹ one-sided endpoint traces. Across x=0 use lifted x, so the first left value equals the value at 1 minus one. The two fold jumps of q then sum to `1−(1+ε²)∫_0^1 η`. If ∥η∥₂ exceeds a fixed small constant, the membrane energy already gives W≥cλ. Otherwise the jump sum is at least 1/2 and there is a fold with jump magnitude at least 1/4. This choice can be made after mean subtraction.

At this fold c take opposite dyadic rings on the line, I_k^± between distances r_0·2^(-k-1) and r_0·2^(-k) on their respective sides, with fixed small r_0. Over both rings the difference of means of q differs from its one-sided jump by at most C sqrt(r_0·2^(-k))∥η∥₂, by the one-dimensional H¹ bound on each side. The means of x differ by at most 2r_0·2^(-k). Choose r_0 small so both errors together are at most 1/16 for all k.

Two elementary H^(1/2) facts then quantify the competing terms. On either side, adjacent dyadic ring means of v have squared increments summable with bound C E_bulk: by Jensen each is bounded by the fractional seminorm integral restricted to the adjacent pair, since the pair length product is comparable to the squared maximal separation. These pair sets are disjoint over k, and the initial ring means have magnitude ≤C sqrt(E_bulk) by the L² trace bound. Hence
```
|mean_(I_k^+) v|+|mean_(I_k^−) v| ≤ C sqrt((k+1) E_bulk).
```
Similarly opposite-ring mean differences of u have squared sum bounded by C E_bulk, because their opposite pair sets are disjoint and ring lengths and distances again have the stated scaling. For every k with k+1≤c_1/(ε² E_bulk), the εv contribution to the q jump estimate is small, so the absolute opposite-ring difference of u is bounded below by a fixed positive constant. If there are fewer than two such scales, already E_bulk≥c ε⁻². Otherwise their number is ≳1/(ε² E_bulk), and summing those nonzero u differences yields `E_bulk≥c/(ε² E_bulk)`. Thus in the small-η case E_bulk≥c/ε. The two cases plus the bulk baseline yield the claimed lower. No point evaluation of an arbitrary H^(1/2) trace was needed; only q has one-sided endpoint values.

## 2. Upper bound: logarithmic collars trade vertical against horizontal cost

Flatten each graph by z↦z−εF(x), a uniformly bi-Lipschitz coordinate shift. On each flattened graph, choose vertical trace v with two logarithmic bumps, at x=0 and x=1/2, of signed heights +1/(4ε) and −1/(4ε). Construct their ambient extensions as radial logarithmic cutoffs in the x,z cross-section centered at the corresponding fold points. For a small fixed r_0 and integer N≥1 take the radial profile
```
ψ_N(ρ)=1 on ρ≤r_0 exp(−N),
ψ_N(ρ)=log(r_0/ρ)/N for r_0 exp(−N)<ρ<r_0,
ψ_N(ρ)=0 on ρ≥r_0.
```
The four ambient supports for the two sheets are disjoint. The unscaled cutoff's gradient energy is 2π/N, and its L² norm squared is O(1/N). Hence the vertical trial has H¹ cost O(ε⁻²/N).

For each sheet prescribe horizontal trace
```
u(x)=−x−ε v(x)              for 0<x<1/2,
u(x)=−x+1/2+ε v(x)          for 1/2<x<1.
```
The chosen signed heights make it continuous at 1/2 and periodic at 0. The resulting q is constant on each open face: the axial membrane strain vanishes exactly there, and invariance in y makes all other membrane components zero. These u have uniformly bounded sup and total variation; their Lipschitz bound is O(exp N) since |εv'| is bounded by a constant times exp(N). The H^(1/2) energy of u is consequently O(1+N). One direct estimate uses the translation form of the fractional seminorm: for small h,
```
||u(·+h)−u||₂² ≤ min(C |h|, C exp(N) h²).
```
The first follows by bounded sup and the BV translation estimate; the second by ∫|u'|²≤∥u'∥∞ TV(u) and the L² translation bound. Integrating against dh/h² gives the logarithm. Extend u from each flattened sheet with a bounded H^(1/2)-to-H¹ extension (e.g. periodic Fourier decays in a fixed vertical collar); take the two collars disjoint and undo the flattening. This adds bulk energy O(1+N). These finite N traces are Lipschitz; using smooth approximations to the shear, the cutoff and the vertical extensions yields admissible weak trials with the same trace-energy limit as in the roughness note.

The combined zero-membrane trial therefore has bulk energy ≤C(1+N+ε⁻²/N). Choose N comparable to ε⁻¹ to obtain O(ε⁻¹). For smaller λ the affine trial instead gives O(1+λ). The short scale r_0 exp(−N) is part of the mathematical construction: an extra rounding or length constraint can change this regime and is not covered by the theorem.

## Replay

Run `python3 check.py | cmp - replay.txt`. Rational checks verify fold continuity/periodicity, dyadic length factors and the balancing comparison. The trace estimates and continuum conclusion are the written analytic proof, not a finite-element or fabrication result.
