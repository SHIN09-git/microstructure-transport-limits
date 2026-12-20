# A vertical-curvature trace penalty sets a different logarithmic fold cutoff

Research note, author checked, not peer reviewed. The [rounded-fold result](../rounded-fold-exact-joint-limit/README.md) sets the release length by geometric rounding. Here the triangular folds are kept sharp, but an additional mathematically explicit **vertical trace regularizer** is imposed. This is a bending-like quadratic surrogate, not a derivation of geometric shell curvature at a crease or the Steigmann–Ogden interface model. We use the same two extruded sheets, homogeneous |e|² bulk, macroscopic E=e_x⊗e_x and exact open-face membrane traces. This is small-strain theory, not a device or processing prescription.

For both graph traces add (kappaint_0^1 |v''(x)|^2dx), where (v) is the vertical component of the total trace displacement (the chosen affine E contributes zero vertically), and impose periodic H² regularity for it. Primes refer to the fixed x coordinate; the penalty is not covariant surface curvature. Let W_Reg denote this augmented cell energy. For 0<κ≪1 put (H_kappa=1+log(1/kappa)). Uniformly for the small parameters,
```
W_Reg ≍ 1 + min{λ, ε^(−2)/min(ε^(−1),H_κ)}.
```
More precisely, if (epsilonlog(1/kappa)	o L_kappain(0,infty)) and (lambdaepsilon	oetain(0,infty)), then
```
ε W_Reg → 2β/[1+3β tanh(2 L_κ/(3π))].
```
For β=∞ the formula limits to (2/[3	anh(2L_kappa/(3pi))]). The effective logarithmic horizon is **one third** of the log-penalty parameter, reflecting the order gap between the bulk H^(1/2) trace energy and the fourth-order trace penalty.

## 1. Sharp order, including the cutoff

Average in y as before and flatten. The membrane variable per face is (q=x+u+epsilon s v), (s=pm1). Its two jumps plus its integrated slopes give one. Since v is continuous and u belongs to H^(1/2), u cannot jump at a crease where its one-sided values exist: any unequal one-sided H¹ traces produce a logarithmically divergent fractional seminorm. The one-sided values here exist for u from q's H¹ face regularity and v∈H². Thus each jump is exactly ±2ε v at the corresponding crease. If membrane strain is small, at least one such jump has magnitude bounded below. Subtract ambient displacement means first (the sum of jumps is unchanged). The trace mean of v is bounded by the bulk energy, and Cauchy–Schwarz in Fourier series gives
```
|v(c)−mean(v)|² ≤
 C (E_bulk+κ E_reg) Σ_(j≥1) 1/(j+κ j^4)
 ≤ C (E_bulk+κ E_reg) H_κ.
```
Here (E_mathrm{reg}=sum_mathrm{sheets}int |v''|²) before multiplying by κ; the cutoff in the reciprocal sum is (jsimkappa^{-1/3}). Consequently the augmented bulk-plus-regularizer cost is at least (cepsilon^{-2}/H_kappa) in the small-membrane-strain case. The old two-sided dyadic lower from the sharp-fold note still gives (c/epsilon) in that same case. The alternative of large membrane strain costs cλ, and the bulk baseline gives the added constant.

For the upper use the fixed-radius logarithmic bumps from the sharp-fold proof, with inner radius (r_0 e^{-N}), smoothing the transitions while preserving the exact plateau levels ±1/(4ε). Horizontal trace and bulk cost are unchanged in order and the membrane can be made exactly zero. Now the vertical second derivative adds at most (Ckappaepsilon^{-2} e^{3N}/N^2): over the logarithmic part v'' is bounded by (C/(epsilon N x^2)) at distance x from a crease, and the smooth plateau transition has width comparable to its inner radius and the same bound there. Choose (Nasympmin(epsilon^{-1},H_kappa)) with (3Nlelog(1/kappa)) when this bound is limiting (use a sufficiently small fixed constant in N). This gives the claimed upper order; the affine trial gives the λ alternative and zero regularizer.

## 2. The critical scaled trace comparison

For the exact coefficient let (r_kappa=kappa^{1/3}) and (t_kappa=epsilonlog(r_0/(2r_kappa))	o L_kappa/3), where r_0 is the fixed small outer corner radius. In a bounded scaled-energy sequence the H² estimate over a symmetric interval of radius (r_kappa) gives
```
|v(c)−mean_(c−r_κ,c+r_κ) v| ≤ C r_κ^(3/2) ||v''||₂ .
```
This follows from the one-dimensional integral Taylor remainder; the affine term cancels under symmetric averaging. Multiplying by ε yields O(sqrt ε), since κE_reg≤C/ε and (r_kappa^{3/2}=kappa^{1/2}). Drop the fixed low horizontal modes as in the sharp-fold proof (ε times their sup traces is o(1)). In the high-mode scalar comparison extension, compare that symmetric line average with the ambient circle average of radius (2r_kappa). The difference is bounded by C times the gradient norm on the surrounding radius-(3r_kappa) disk: rescale, subtract the disk mean, and use the fixed-domain trace and Poincaré inequalities. Multiplying by ε makes this O(sqrt ε) as well. Thus the signed logarithmic radial mean V satisfies the endpoint condition (V(L_kappa/3)=Delta/2) in the limit, because the physical fold jump is exactly ±2ε v(c). This replaces the rounded-core average in the preceding exact proof.

At positive logarithmic distances below that finite horizon all other semicircle estimates from the sharp fold remain unchanged. Hence the scalar local integral is now the finite interval one
```
inf_(V(0)=0,V(L_κ/3)=Δ/2)
 ∫ [2π (V')² +(2/π)(Δ−2V)²]dt
 = Δ² coth(2 L_κ/(3π)).
```
The elastic high-frequency ratio is still 2/3, unaffected by the extra nonnegative trace term, which was only needed to enforce the terminal value and may be dropped in this lower.

## 3. Recovery and coefficient

Use the same finite-horizon minimizing radial profile and centered horizontal angular extension as in the rounded-fold proof, but with inner plateau radius comparable to (r_kappa) and the exact sharp-fold q jumps enforced by the plateau values. Smooth the radial derivative around that plateau over a width comparable to (r_kappa). In scaled logarithmic coordinates the width is O(ε) and does not change the limiting bulk or membrane cost. The limiting V slopes are bounded for fixed positive finite (L_kappa), so in physical radius the resulting vertical second derivatives on the sheet have squared integral (O(r_kappa^{-3})): away from the plateau they are O(radius^(-2)), while at the smoothed plateau the same bound applies. Thus the scaled **additional** trace cost is ε κ O(r_kappa^-3)=O(ε) and vanishes. The q slopes can still be prescribed exactly; u is chosen from q and the smoothed v on each open face, with the unchanged matching tip values.

The two-fold optimized bulk cost per sheet is then ( (1/3)coth(2L_kappa/(3pi)) d^2 ) at total jump d. Adding β(1−d)² and minimizing gives the coefficient stated at the beginning, with two sheets. No actual physical bending constant is fitted; the 1/3 is specific to the chosen second-derivative trace regularization.

## Replay

Run `python3 check.py | cmp - replay.txt`. Exact checks verify the Fourier cutoff order, the inner-scale balance, and the final scalar minimization. The physical-corner and trace limit arguments are analytic, not a discretized simulation.
