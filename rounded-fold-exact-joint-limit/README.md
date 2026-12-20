# Exact joint cutoff for exponentially rounded winding folds

Research note, author checked, not peer reviewed. This refines the [rounded-fold order law](../rounded-fold-membrane-cutoff/README.md) and [sharp-fold exact crossover](../sharp-fold-exact-membrane-coefficient/README.md) to a joint coefficient. We keep their symmetric fixed mollification of the period-one triangular F at width r, two displaced-by-half graph interfaces z=εF_r(x), E=e_x⊗e_x, constant bulk density |e|² and the same ideal facewise membrane penalty. This is static linear elasticity, not bending, edge mechanics, a finite-load operating regime, or a claim that the exponentially small radii model actual manufacturing.

Suppose ε↓0, `ε log(1/r)→L∈(0,∞)`, and `λ ε→β∈(0,∞)`. Then
```
ε W_(ε,r,λ)(E) → 2β/[1+3β tanh(2L/π)].
```
If β=∞ instead, the limit is `2/[3 tanh(2L/π)]`. Constants use the specified bulk and surface normalization. Taking L→∞ in this formula recovers the sharp-fold coefficient. We do not assert here the full additional limit L→0 with independently diverging λ, beyond the prior two-parameter order law.

## 1. Rounded-core jump and its scaled radial boundary value

Use the same convex y reduction and flattening as in the sharp-fold note, and let u,v denote flattened horizontal and vertical displacement traces on one sheet. On either outer face (q=x+u+epsilon S_r v) has derivative ((1+epsilon^2)eta) since (S_r=F_r') is a constant ±1 there. Define the core jump Δ_i as the value of q on the right boundary of the radius-r core minus its value on the left boundary, using the affine lift at the periodic end. On the core itself,
```
q'=(1+ε² S_r²)η+ε S_r'v,
```
so (Delta_i=epsilonint_{	ext{core}} S_r' v+o(1)) when the scaled energy is bounded and λ ε stays positively bounded below. The discarded core membrane integral is (O(sqrt r|eta|_2)=o(1)). The two core jumps and the outer-face q slopes sum to one per periodic sheet.

As in the sharp-fold proof, discard a fixed finite number of horizontal trace modes and compare the bulk to the scalar-vector minimum extension of the remaining traces, with an arbitrarily small relative loss from the elastic factor 2/3. Write v^H for this vertical extension. The discarded εv has sup O(sqrt ε) on the graph, and ∫|S_r'| is bounded, so the core formula can use the high traces. The following local estimate relates the core average to a circle average in the *flattened* x,z section (with c_i the core center):
```
|∫_(core) S_r' v^H − (∫_(core) S_r') mean_(∂B(c_i,2r)) v^H|
  ≤ C ||∇v^H||_(L²(B(c_i,3r))).
```
Indeed rescale by r to the fixed disk of radius 3. The rescaled core density r S_r' is uniformly bounded, the trace functionals on the unit line interval and radius-2 circle are bounded on H¹, and their weighted difference kills constants. Poincaré gives the displayed gradient bound; the two-dimensional Dirichlet norm is scale-invariant. Multiplying by ε makes the error O(sqrt ε) since the scalar extension's bulk energy is O(ε^(-1)). The core mass is exactly +2 or −2. Thus if (V_epsilon(t)) is ε times the signed angular mean of v^H on the circle with (t=epsilonlog(r_0/ho)), choosing the sign according to the core, then at (t_epsilon=epsilonlog(r_0/(2r))	o L) one has
```
Δ_i = 2 V_ε(t_ε) + o(1).
```
Radial Dirichlet control gives H¹ compactness of these mean functions on any fixed t interval and V(0)=0, as in the sharp-fold proof. In particular the limiting condition is V(L)=Δ_i/2, not a free-end condition on the logarithmic radius variable.

## 2. Leading corner cost on a finite logarithmic interval

For t in compact subintervals of (0,L), opposite rays meet the outer constant-slope faces since their radii are much larger than r. Their u difference tends in L² to (Delta_i-2V(t)) up to orientation sign: q variations between core boundary and radius ρ are (O(sqrt{ho}|eta|_2)); discarded low horizontal differences are (O_K(hoepsilon^{-1/2})); scaled angular deviations of v from its mean tend to zero. These are the same radius estimates used in the sharp-fold proof. Together with the fixed-annulus initial value and the core boundary value above, their scalar lower per fold is
```
inf_(V(0)=0, V(L)=Δ_i/2)
 ∫_0^L [2π(V')²+(2/π)(Δ_i−2V)²] dt
  = Δ_i² coth(2L/π).
```
The equation follows by setting (Y=Delta_i-2V); the minimizer is (Y=Delta_isinh(2(L-t)/pi)/sinh(2L/pi)). Corner energies add because fixed outer disks are disjoint. Letting the high-mode comparison loss tend to zero gives the factor 2/3 for elastic energy. Compactness of the V means also bounds the jumps on bounded scaled-energy sequences. The nonnegative energy inside the rounded cores need not be retained for this lower.

For a matching upper, use the finite-interval minimizer with (L_epsilon=epsilonlog(r_0/(C r))) for fixed C>2, so the vertical profile has reached its constant plateau on the entire rounded core. Its signed plateau magnitude is (Delta_i/(2epsilon)). Set the actual horizontal trace derivative to
```
u'=c_0−1−ε S_r v',
```
where c_0 is constant on this sheet. Because the vertical trace is constant on each core, (epsilonint S_r'v=sum_iDelta_i=d). Choosing c_0=1−d makes u periodic and the unnormalized axial strain numerator exactly c_0. On the outer constant-slope regions the resulting full q is affine with that same slope and with the specified jumps across the cores up to O(r). The scalar bulk extension in each annulus is the radial vertical profile and the linear angular interpolation of these exact horizontal ray traces. Its scaled radial-horizontal energy vanishes as before. Inside the plateau the horizontal ray traces differ from their common affine extrapolation only by O(r) around its outer circle (indeed u' is constant there); a local interpolation of this bounded-scale correction costs vanishing scaled energy. The vertical profile is constant in the core. The construction is regular after harmless smoothing of the outer cutoff and plateau transition while retaining the exactly prescribed traces. The corresponding low-mode trace amplitudes stay bounded as before since (|v|le Clog(r_0/ho)) with L bounded away from zero. Therefore elastic minimization with these traces costs only 2/3 times the scalar leading energy, using the same high-mode limit. No data from radii below r are needed for this comparison.

## 3. Optimize the two jumps per sheet

For each sheet the limiting scaled membrane energy is bounded below by β(1−d)² by Jensen on the exterior faces, whose total length tends to one; the upper trace just constructed attains this (it uses constant unnormalized axial strain on the whole smooth sheet and (S_r) is bounded). If β=∞ the constraint is d=1 and the upper trace has zero membrane strain exactly. The least corner bulk energy for fixed d is achieved at two equal jumps and is ((1/3)coth(2L/pi)d²). Hence the per-sheet minimum is
```
min_d [(1/3)coth(2L/π)d² + β(1−d)²]
 = β/[1+3β tanh(2L/π)].
```
There are two sheets and the local constructions are disjoint. This proves the formulas.

## Replay

With Python 3 and SymPy, run `python3 check.py | cmp - replay.txt`. It checks the exact finite-interval corner Euler solution and boundary work, plus the elastic jump/membrane minimization. The rounded-core boundary condition is justified by the scaled trace comparison above, not inferred by a finite grid fit.
