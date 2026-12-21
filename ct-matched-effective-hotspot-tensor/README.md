# Same full effective tensor and exact diffraction, but opposite peak electric-field behavior

Research draft, author-side checked. At a single fixed scalar contrast K=25, two smooth periodic conductors have exactly the same half volume, all oriented two-point phase words, **the entire effective conductivity tensor**, and the same interface. Under one common affine load the peak field in A diverges as the junction rounding radius tends to zero; in B the peak remains bounded uniformly. This closes a limitation of the [earlier exact-pair hotspot example](../ct-checkerboard-hotspot-identifiability/README.md), which did not enforce the bulk tensor. The conclusion concerns global scalar field gradients, not electrical failure or a measured mechanical lifetime.

## 1. Preserve one local patterned junction within a movable far field

Work on the square two-dimensional torus, on the fundamental square centered at the origin, with the same diagonal and anti-diagonal symmetries as in the hotspot example. In a disk of radius less than .02 form two low-phase lobes in the NW and SE quadrants with a single common point at the origin; near this point the high/low pattern is exactly the alternating quadrants. For instance the two sufficiently small quarter-disks can have their outer corners smoothly resolved with symmetric perturbations, leaving their two straight axes unchanged near the origin. Their total area is v<pi(.02)^2. As in the earlier note, use a fixed local smooth, area-preserving rounding template scaled to eps inside the origin disk. This removes the only crossing and preserves the area v of the low lobes and both reflections.

Surround this local defect with a single high inclusion whose far boundary is a smooth star-shaped radial graph entirely inside the square and containing a fixed central ball that encloses the two lobes. Choose its area to be .5+v, so the high phase after the removal and small area-preserving rounding is exactly .5. The complement defines B with the same constituent values 1 and K (the high and low labels are swapped). Exact two-point and mixed-pair matching follow from the half-volume complement identity. The interface is identical across each pair.

Use a one-parameter family of such surrounding inclusions. At its first endpoint the outer inclusion is a disk of radius R_0, with pi R_0²=.5+v. At its second endpoint approximate the spanning axial cross \(\{|x|\le w\}\cup\{|y|\le w\}\) inside the square, with area .5+v, by a smooth symmetric star-shaped inclusion with the same area and strictly inside the square. This is possible by a slight inward radial shrink of the cross, smoothing its radial function and a small width adjustment: the width-to-area map 4w−4w² is strictly increasing here. The cross and disk radii can both be bounded below away from the defect disk. Deform between their radial graphs by linear interpolation of their **squared** radii. This preserves enclosing area and the two symmetries, stays inside the open square, and is a compact smooth family away from the fixed defect. For each fixed eps, the coefficients are continuous in measure along this path.

## 2. Force the determinant K between the endpoints

At the disk endpoint use an affine-periodic trial whose gradient is zero within the enclosing disk (including the lobes). Continue the affine function e·x outside radius R_2=.49, and in the annulus use the harmonic degree-one radial interpolation of value zero at R_0 and e·x at R_2. Direct annular energy gives
\[
 e^T A_{\rm disk} e
 \ \le\ |e|^2\left(1+
       \frac{2\pi R_2^2 R_0^2}{R_2^2-R_0^2}\right).
\]
The transition annulus and exterior are entirely low phase, so this estimate does not contain K or the origin rounding. With \(R_0^2<.17\), the rational checker bounds the square of this factor strictly below K=25, giving det A_disk<K.

For the ideal cross (before truncating at the square boundary), w>.14. Its horizontal and vertical strips outside the central radius .02 contain full channels of straight fibers, each with total transverse width at least \(2(w-.02)\). For any periodic corrector, the integral of \(e_x+\partial_x\chi\) along every horizontal full fiber is e_x; Cauchy–Schwarz bounds its squared integral below by e_x². Use the high phase on these fibers, and the corresponding argument with the vertical component. The two bounds add without double counting a gradient component. Thus \(A_{\rm cross}\succeq 2(w-.02)K I\), and the determinant is strictly above 25. This bound is unaffected by the central defect or its rounding. At fixed finite K, effective tensors are continuous under measure convergence of the binary indicators. For example subtract the weak corrector equations and bound the gradient change by the norm of the limiting corrector field on the changed set, which vanishes by absolute continuity of its energy integral. Choose a sufficiently close smooth cross approximation once; its unrounded determinant is still above K, and for all small rounding eps so is its rounded one.

By continuity there is a parameter s_eps on the smooth enclosing-shape path with det A_eff(s_eps,eps)=K. In planar periodic scalar conduction, reciprocal duality gives
\[
 B_{\rm eff}=K\,J^T A_{\rm eff}^{-1}J
             =\frac{K}{\det A_{\rm eff}}\,A_{\rm eff}
             = A_{\rm eff},
\]
where J is the quarter-turn and both tensors are symmetric. This follows by rotating the divergence-free flux to a locally potential field and rotating the original gradient to a divergence-free field, then equating their means over the periodic cell. Indeed the coefficient of B is K divided by the coefficient of A. No isotropy or numerical equality test is required: all entries of the bulk tensors agree exactly at the selected parameter.

## 3. Uniform hotspot separation along the path

Take the common affine load e=(1,1). For **every** enclosing-shape parameter and for its phase complement the same symmetry imposes zero/one data on the two diagonal-periodic strip faces, giving positive sector trace at the origin and the same mixed angular boundary conditions as in the parent. The active exponent is \(\gamma=(4/\pi)\arctan(1/5)\) for A and the first exponent for B is 2−gamma>1. The annular energy coefficient of A's first mode is uniformly positive along the compact unrounded family: the correctors converge in H¹ as the parameter varies, giving continuous fixed-radius trace projection, and every projection is positive by the strip maximum principle and the positive angular mode. Upper estimates are likewise uniform by the global energy bound and the common angular spectra.

The same area-preserving rounding proof now works uniformly while selecting s_eps. The weak gradient perturbation is O(eps^gamma) for A and O(eps^{2−gamma}) for B; a sufficiently large fixed multiple of the rounding radius retains enough of A's singular-mode annular energy to give the lower peak. Piecewise smooth transmission estimates away from the rounded core and the fixed scaled template inside it supply the upper bounds, with uniformly smooth enclosing interfaces and separation away from the origin. Thus \(\|\nabla u_A\|_\infty\asymp\epsilon^{\gamma-1}\) while \(\|\nabla u_B\|_\infty=O(1)\). This holds for both specimens at their exactly matched parameter for each small eps, not merely as a tensor difference tends to zero.

The finite checker verifies the strict endpoint determinant brackets with rational bounds; it does not solve for s_eps or a finite peak amplitude. The matching mechanism uses standard two-dimensional reciprocal duality and the underlying angular transmission exponent; the combination shows why exact bulk tensor information still does not identify material hotspot behavior in this fixed-contrast model. No claimed stress-corrosion, power-failure or experimental significance is inferred without a separate model or data.

    sha256sum -c SHA256SUMS
    python3 check.py | cmp - replay.txt
