# A finite depth calibration makes noisy through-ray transport Lipschitz stable

Research stage, author-side analytic and arithmetic check. Consider registered separated binary stacks of p high intervals per vertical ray on a laterally periodic slab, endpoints of uniformly bounded C^{1,1} norm (higher smoothness does not hurt). Record normalized full-height through-rays at all slopes in a fixed open ball about the vertical, with a fixed smooth nonnegative weighting positive on a neighborhood of zero and supported at sufficiently small slopes, and additionally the **p+1 complex axial coefficients** of the phase at vertical frequencies n=0,1,…,p (n=0 real). They are depth-sensitive averages, not additional assertions about what a through-ray detector already records; DC can be taken from the through-rays. For L² error δ in the through data and Euclidean error δ in these finitely many axial averages, the optimal transport error is Θ(δ), for both finite positive scalar conductivity and fixed-viscosity no-slip Stokes mobility in their graph geometries. This includes the C^{1,1} endpoint. It is a continuum observation norm, **not** a finite-bit bound, numerical conditioning claim uniform in aperture, or instrument validation.

Without a depth calibration see the [exact through-ray conductivity ambiguity](../ct-through-slab-side-ray-obstruction/README.md) and [conditional side remedy](../ct-targeted-side-ray-recovery/README.md). The new point here is stability with *both* parts of the data noisy, not just recovery under exact off-axis agreement. The proof uses a gap in the linearized multiwall observation operator plus nonlinear control, rather than analytic continuation of noisy off-axis data.

## 1. Linearization on graph coordinates

Use phase intervals entirely within an anchored z lift, alternating endpoint signs s_j. Write H_j(y) for endpoints and chi(u)≥0 for a smooth slope density compactly supported in a small ball U, positive on an open set. The ball is fixed and small enough that |u| times the uniform graph-slope bound is <1/4; choose also |u|<1/8. At slope u, every endpoint intercept is resolved monotonically by the map
```
P_{j,u}(y)=y−u H_j(y),   det DP_{j,u}=1−u·grad H_j(y)>0 .
```
Use the periodic lift to prove global invertibility by contraction, or invert y=x+u H_j(y). Then the through phase is the sum of signed intersection heights. For endpoint increment d_j its first derivative is sum s_j L_j d_j, where
```
(L_j d)(x,u)= d(y)/(1−u·grad H_j(y)),  y=P_{j,u}^{-1}(x).
```
All data L² norms use horizontal Haar measure times chi(u)du. The axial derivative is the finite vector B_H d with components `sum_j s_j integral d_j(y) exp(−2pi i n H_j(y)) dy`, n=0,…,p (choose the same signs as endpoint differentiation).

## 2. Separated walls yield a diagonal-plus-compact Gram operator

In the diagonal L_j*L_j, change x=P_j(y): the operator is multiplication by integral chi(u)/(1−u·grad H_j) du, uniformly bounded below. For j≠l write y_l=P_l^{-1}(P_j(y)), so y_l−y=u D with D=H_l(y_l)−H_j(y). At any contributing slope, same-horizontal graph separation and the Lipschitz bound imply |D|≥d_gap/(1+|u|Lip H_l), since |H_l(y_l)−H_l(y)|≤Lip H_l |u D|. Also |y_l−y|<1/8, so the local torus displacement has an unambiguous lift. For fixed y, differentiating in u gives
```
(I−u⊗grad H_l) D_u y_l = D I,  det D_u y_l = D²/(1−u·grad H_l).
```
The inverse slope is (y_l−y)/D; the map is injective on the support. In the cross Gram form, the x Jacobian canceled the factor from L_j, and the remaining factor from L_l cancels this slope change. Its kernel is exactly
```
chi((y_l−y)/(H_l(y_l)−H_j(y))) / |H_l(y_l)−H_j(y)|²
```
on its contributing lift, with zero elsewhere. The fixed gap and smooth cutoff give a bounded continuous periodic kernel: one may insert a smooth cutoff vanishing for |D|<d_gap/2 without changing any contributing pair. The cross terms are Hilbert–Schmidt. The full Gram including B_H*B_H is diagonal bounded below plus compact; it varies continuously in **operator norm** as H varies in C¹, by uniform bounds and dominated convergence of its kernels. This conclusion is about Gram, not claiming operator-norm convergence of individual composition pullbacks.

## 3. The axial observations remove the entire null space

If the linearized through data vanish, the distribution
`sum_j s_j d_j(y) delta(z−H_j(y))`
has no nonzero horizontal Fourier modes. Indeed, for each nonzero k the recorded u values supply its vertical Fourier transform on an open interval as in the [exact quotient result](../ct-targeted-side-ray-recovery/README.md); compact vertical support makes the transform entire. Vanishing almost everywhere in the measured slope ball suffices by continuity. Therefore for almost every y the signed atomic measure at that y is a single common vertical measure. This assertion follows also by testing a countable dense family of vertical smooth functions before discarding a common null set of horizontal points. If B_H d also vanishes, that common measure has Fourier moments −p,…,p zero (real signed weights imply conjugacy). It has at most 2p atoms, with distinct support at each ray by separation. The Vandermonde system on any 2p consecutive integer indices in that range forces every weight zero (or use the first r of those for r atoms). Thus d=0.

Positive diagonal plus compact and trivial null give a strictly positive lower spectral bound for the Gram. To see uniformity, otherwise take H_n→H in C¹ using the fixed C^{1,1} prior, normalized directions d_n, and quadratic forms decreasing to zero. The Gram converges in norm. Weak compactness and positivity give a limiting direction in the null space, hence d_n⇀0; the fixed compact term has quadratic form tending to zero, while the diagonal remains bounded below. Contradiction. Consequently
```
||d||_2 <= C ( ||sum_j s_j L_j d_j||_2 + |B_H d| ).
```

## 4. Nonlinear local-to-uniform comparison

For H and H+d close in C¹, differentiate along H+theta d and then integrate. At any fixed x,u, if y_0 is the base inverse and y_theta the intermediate one, contraction gives |y_theta−y_0|≤C |d_j(y_0)|. The numerator variation of L_j d_j is bounded by ||grad d_j||_infty |y_theta−y_0|. The denominator variation is bounded by C(|y_theta−y_0|+||grad d_j||_infty) using the original C^{1,1} bound. In L², uniformly in theta and slope, the Taylor remainder is at most C||d||_{C¹}||d||₂. The axial finite-moment remainder has the same bound by ordinary Taylor. The uniform operator inequality therefore yields local Lipschitz stability of the graph heights in L².

For comparison of any two prior candidates with small combined data difference, compactness in C¹ ensures they are C¹-close: otherwise subsequential distinct limits would be exactly observation-equal. Exact through equality leaves only a vertical-only difference; adding equal axial modes gives identical vertical moments n=0,…,p at every horizontal point (or first almost everywhere and then by continuity). The [separated interval moment injectivity](../ct-blurred-stacked-layer-minimax/README.md) identifies their endpoints. Thus the local estimate holds uniformly at sufficiently small data noise. The same prior bounds global error at larger δ. No estimate relying on analytic continuation with noisy measurements has been used; it appears only in exact kernel and global uniqueness steps.

## 5. From height stability to transport

Let epsilon=||d||₂. For scalar conductivity the first shape variation is bounded by C epsilon, since signed graph stress is uniformly bounded on the prior. The fixed-strip quadratic error is at most C(epsilon²+||grad d||²₂); periodic integration by parts with bounded Hessians gives ||grad d||²₂≤C epsilon. The wall map is admissible by the C¹ closeness already obtained. This proves Lipschitz conductivity. For Stokes use the [localized Piola remainder with the second derivatives](../ct-stokes-phase-bit-minimax/README.md). The C^{1,1} bound gives ||d||∞≤C epsilon^{2/3}: at a point of maximum absolute height difference, a horizontal disk of radius comparable to sqrt(maximum) retains at least half the value. Take strip thickness h comparable to sqrt(epsilon), hence h≫||d||∞. The Stokes remainder terms h||grad d||²₂, h^-1 epsilon², and h³||D²d||²₂ are all O(epsilon^{3/2}); the cutoff/base-Hessian term h||d D²H||²₂ is smaller. The Piola perturbation is uniformly small since h||D²d||∞→0, grad d→0, and ||d||∞/h→0. Its linear term has bounded wall stress, so the Stokes error is likewise O(epsilon). A prior-consistent admissible candidate converts this diameter bound to an estimator. Sharpness to order δ follows by a small uniform thickness perturbation of a flat channel: the through and axial discrepancies are O(|t|), while the tangential arithmetic conductivity (distinct phases) and no-slip Poiseuille mobility both vary linearly with thickness at a nondegenerate flat base. This lower bound does not require proving a separate result for a class with prescribed exact phase volume.

Run `python3 check.py | cmp - replay.txt` and `sha256sum -c SHA256SUMS`. The check uses rational sample Jacobians, flat cross-kernel determinant identities, and exact finite noise exponents; it is not a numerical CT experiment or a replacement for the operator proof.
