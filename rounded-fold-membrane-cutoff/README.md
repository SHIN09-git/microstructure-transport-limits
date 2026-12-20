# Rounding a membrane fold cuts off the logarithmic release mechanism

Research note, author checked, not peer reviewed. A fixed smooth corrugation has a membrane transition of order ε⁻², whereas the [exact triangular fold](../sharp-fold-membrane-transition/README.md) has order ε⁻¹. This note gives a two-parameter sharp order between those regimes for **specified smooth rounding** of the triangular profile. The setting is the same static small-strain full-solid elasticity plus nonnegative membrane energy, no bending, edge penalty, residual stress, manufacturability or finite-load claim.

Start with the period-one triangular F of the preceding note, and let F_r be its convolution with a fixed standard nonnegative smooth even mollifier supported within distance r. Set S_r=F_r'. For all sufficiently small r, S_r=+1 or −1 outside the two cores of radius r around the folds, and its derivative has net jumps +2 and −2 on those cores. The twin interfaces are z=ε F_r(x) and z=1/2+ε F_r(x); impose E=e_x⊗e_x, and put (H_r=1+log(1/r)) in period units. There are fixed c,C>0 independent of small ε,r and λ>0 such that
```
c[1+min{λ, ε^(−2)/min(ε^(−1),H_r)}]
 ≤ W_(ε,r,λ)(E) ≤
C[1+min{λ, ε^(−2)/min(ε^(−1),H_r)}].
```
For fixed positive rounding r this is the smooth ε⁻²-order release at high λ. Shrinking r increases the release capacity logarithmically, until exponential-scale rounding (H_r gtrsim ε^{-1}) reaches the sharp-fold order ε⁻¹. All comparisons are for this rounding family and stated energy.

## 1. Two complementary lower bounds

Average in y as in the earlier notes. Let u,v be the first and third trace components of the mean-zero corrector on one graph, and η its unit tangent membrane strain. Then
```
(1+ε² S_r²) η = 1+u'+ε S_r v',
∫(1+ε² S_r²)η = 1−ε∫ S_r' v.
```
Flattening by the uniformly Lipschitz coordinate shear and periodic Korn give `∥u∥_(H^(1/2))+∥v∥_(H^(1/2))≤C sqrt(E_bulk)`. If ∥η∥₂ is larger than a fixed small constant, the membrane term costs ≥cλ. Otherwise `|ε∫S_r' v|≥1/2`, and at least one of the two rounded cores contributes magnitude ≥1/4.

First, `∥S_r'∥_(H^(−1/2))²≤C H_r`. Indeed its L¹ norm is bounded independently of r and `∥S_r''∥₁≤C/r` because S_r' is the signed sum of two scaled mollifiers and S_r'' the corresponding derivative sum. Thus every positive Fourier magnitude of S_r' is bounded by `C min(1,1/(r|k|))`, and summing its squared H^(-1/2) weights yields a harmonic sum up to 1/r plus a bounded tail. The exact integral identity therefore implies
```
E_bulk ≥ c ε^(−2)/H_r
```
in the small-η case.

Second, use the core carrying a fixed-size term (J=epsilonint_{mathrm{core}} S_r' v). Choose opposite dyadic rings outside that core, centered on its fold and extending to a fixed small radius r_0, stopping before their inner radius hits r. There are order H_r such scales. For points x^− and x^+ in opposite rings, integrate the local strain identity and by parts:
```
u(x^+)−u(x^−) = J − (x^+−x^−)
  +∫_(x^−)^(x^+) (1+ε² S_r²)η
  − ε[S_r(x^+)v(x^+)−S_r(x^−)v(x^−)].
```
The boundary S_r values are constant on their respective outer rings. The first two error terms after J are uniformly small by r_0 small and ∥η∥₂ small. Thus the opposite-ring means of u differ by a fixed amount for every available k with (k+1le c/(epsilon^2 E_mathrm{bulk})): the same-side dyadic trace estimate from the [sharp-fold result](../sharp-fold-membrane-transition/README.md) bounds the v ring means by C sqrt((k+1)E_bulk). For rigor the integrated equation may be averaged over both ring variables via the smooth approximation defining the admissible membrane space; the trace norm and the displayed smooth S_r make the limits continuous. Summing the squared u differences by its H^(1/2) trace bound leads to a bound (E_mathrm{bulk}gtrsim min(H_r,(epsilon^2 E_mathrm{bulk})^{-1})) when at least two scales fit; otherwise already (E_mathrm{bulk}gtrsimepsilon^{-2}), or the preceding Fourier bound dominates. If (H_rgtrsimepsilon^{-1}), this dyadic estimate forces (E_mathrm{bulk}gtrsimepsilon^{-1}). For smaller H_r the first estimate already implies at least that much. Together they bound the bulk cost below by the displayed release order in the small-η case; combining with the large-η case and the bulk baseline proves the full lower.

## 2. Exact release with plateau covering the rounded cores

Use the [logarithmic radial cutoffs](../sharp-fold-membrane-transition/README.md) centered at the two fold positions on each flattened sheet, with vertical values (+1/(4epsilon)) and (−1/(4epsilon)). Choose depth N≥1 so that their inner plateau radius `r_0 exp(−N)` is at least r. Thus v is constant on each entire support of S_r'; both signs give
```
ε∫ S_r' v = 1 .
```
Prescribe the horizontal trace by `u' = −1−ε S_r v'` on each whole period. The displayed equality makes its mean derivative zero, so the trace is periodic, and its membrane strain vanishes exactly. Its sup and BV norm are O(1) (use |S_r|≤1 and uniform ε times the variation of the scaled log bumps); its Lipschitz norm is O(exp N). The same H^(1/2) and extension estimate as in the sharp-fold analysis gives horizontal bulk cost O(1+N). The explicit radial vertical extensions cost O(ε⁻²/N). All supports remain separate and the graph flattening is uniformly bi-Lipschitz. Smoothing the finite-depth radial cutoffs within their transition zones, preserving the core plateaus, does not change the comparison.

Taking N comparable to `min(ε^(−1),H_r)` subject to its plateau upper bound yields the stated release cost (C[1+epsilon^{-2}/min(epsilon^{-1},H_r)]). The affine trial gives (C(1+lambda)) instead; take the better. The sharp-fold limit can develop extremely small active length scales; the present assertion controls one explicitly rounded model rather than assuming those mathematical scales are realizable.

## Replay

Run `python3 check.py | cmp - replay.txt`. Rational checks verify the core-jump balance, the periodic trace condition, and order equivalence of the two barriers and the joint cutoff optimization. The smooth rounding and Sobolev estimates are analytic.
