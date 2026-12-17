# Cubic pair: exact true geometric cut areas and conductivity ratio above 27 in every direction

Research draft, not peer reviewed. A fully cubic refinement of [the true-area cut counterexample](geometric-cut-topology.md). It simultaneously enforces, in both actual phases, ambient-equivalent topology, single connected open components, all three windings, exact half-volume and equality of the true geometric minimum winding cut areas in each axis. At fixed constituent contrast \(10^6\), the scalar effective conductivity ratio is **strictly greater than 27.65**, and the entire all-real-offset eight-point word-distance upper bound is \(9.68354\times10^{-5}<10^{-4}\). The radius is very small and this is a mathematical continuum model, not a manufacturing robustness statement.

## Cubic geometry and matching low-volume compensation

Use the unit flat torus, set
\[
 g=\frac9{2000},\quad s=\frac{1-g}2,\quad b=\frac1{10},\quad
 r=\frac1{8000000},\quad B=\frac{103}{1000},\quad \eta=10^{-6}.
\]
As in the true-area cut construction, the high chamber starts as the cube \([-s,s]^3\), and across the exterior gap in each coordinate axis use a plus-shaped tube \(Q_w=\{|y|,|z|<b,\ \min(|y|,|z|)<w\}\) in its own transverse plane. Both materials use **the same geometry in all three orientations**, so all signed coordinate permutations preserve each whole material. In B each tube has fixed width parameter \(r\). In A each of the three tubes has \(w=r+\operatorname{dist}(t,\{-g/2,0,g/2\})\) in its own local gap coordinate. Its maximum is \(r+g/4<b\), hence no truncation branch is needed. The cross-sectional area increment integrated in one A connector is exactly
\[
 \Delta = (b-r)g^2-g^3/12,
\]
because \(\int\operatorname{dist}\,dt=g^2/8\) and \(\int\operatorname{dist}^2\,dt=g^3/48\) on this interval. The weak tube area is \(q=8br-4r^2\).

Compensate the two high volumes by removing **all eight cubical corner notches**, of equal depth within each medium. Thus the clipped chamber removes the portions where all three \(|x_i|>s-d_j\), using the depth \(d_B,d_A\) uniquely determined by
\[
  (2s)^3+3gq-8d_B^3=\tfrac12,\quad
  (2s)^3+3gq+3\Delta-8d_A^3=\tfrac12.
\]
The larger \(d_A\) still has \(s-d_A>B\) (rational cube comparison in the checker). So no notch reaches a central coordinate plane, a connector attachment, or the strong axial trial currents. The notch volume increase is exactly \(3\Delta\). Notices of physical morphology below concern these explicit chopped-core solids, not holes inside the high material.

There is a periodic ambient homeomorphism sending both partitions to one another. Each connector is mapped by the transverse radial change between the two plus sections, fixed at both attachment faces and the exterior transverse box. Each notched cube is star-shaped about zero with positive continuous radial boundary
\[
     R_j(v)=\min\!\left(\frac{s}{\max_i |v_i|},
                  \frac{s-d_j}{\min_i |v_i|}\right)
\]
where the second term is understood as \(+\infty\) if a coordinate vanishes. Map the radial boundary of one to the other by an increasing piecewise affine map, identical before half the smaller radius and outside a common slightly enlarged cube strictly within the period. For any affected direction, on the varying support all three coordinates have magnitude at least \((s-d_A)/2>b/2\), and at the attachment boundary the min transverse coordinate in an affected direction exceeds \(s-d_A>B>b\). Choose the outer collar so the support never meets any physical connector: in the only part outside \([-s,s]^3\), exactly the same angular inequality puts all three magnitudes \(>s-d_A>b\). Thus this chamber map glues with the connector maps and fixes period faces; its lift acts trivially on winding. The radius functions are continuous, so both maps and their inverses are continuous across all direction boundaries. The extra corner cut volumes are open to exterior and leave the same handlebody topology, not isolated pore pockets. Both actual phases are connected and wind in all three directions by the earlier plus-seam handlebody and exterior straight-line arguments.

## All six geometric cuts and eight-point observations

Use the [same geometric winding-cut definition](geometric-cut-topology.md): a Borel subset of the open phase must intersect every loop of nonzero chosen coordinate winding; its two-dimensional Hausdorff area is minimized. For either high phase, the family of full axial circles at transverse coordinates in \(Q_r\) is intact, avoiding all notches. The high seam section is exactly the same \(Q_r\); the straight-circle projection lower bound gives the exact area q.

For the low phase, every corresponding **central** coordinate slice realizes the entire projection of high onto that transverse plane. The chamber cut corners avoid all three central slices, which still realize the whole chamber projection. The connector parallel to the i axis projects inside the chamber square already present; a connector of a different axis projects exactly the same strip it realizes at \(x_i=0\), since every plus shape contains its two full transverse central lines. These statements hold for each axis separately and are unaffected by the three widenings. Thus the high projection area is \(4s^2+4bg\) in all three directions, both media. All straight low circles outside that projection yield an area lower bound, and the low central slice attains it. The exact low geometric area is \(1-4s^2-4bg\), strictly positive. This establishes all six cut equalities without restricting separators to planar shapes or digitizing the gaps.

The high symmetric difference has measure exactly \(6\Delta\) (three added pipe volumes, three equal removed total volumes at the corners). The same-origin union bound for any real full point words gives
\[
        D_8\le 48\Delta
          =0.0000968353785<0.0001 .
\]
It need not be attained. The exact phase volumes and area equalities do not reduce this bound incorrectly to a two-point statistic.

## Directional continuum certificate

B's x voltage may drop only within the gap at axial slope \(1/g\), giving \(k_B\le[q+(1-q)\eta]/g\). For A take the rectangular flux profile in the earlier note. Along the exterior x gap keep transverse half-width \(b\) in y and \(w(t)\) in z. In the chamber near both x attachments keep the first width b and increase the narrower width from r to b at slope \(\nu=7/4\); then widen the square from b to B at slope \(\tau=5/4\). The wide chamber keeps both at B. These steps fit in the core and avoid every notch since \(B<s-d_A\). The flux one profile is divergence-free and tangent to the walls as before; the different positive finite slopes introduce no normal jump because widths are continuous. Its reciprocal energy is at most
\[
 R_+ =\frac{4}{3b}\log(1+g/(4r))+
   \frac{\nu^{-1}+\nu/3}{2b}\log(b/r)
   +\frac{\tau^{-1}+2\tau/3}{2}(1/b-1/B)+\frac1{4B^2}.
\]
The terms are the four gap flares, two one-width inner flares, two square inner flares, and the constant chamber portion bounded by a whole period respectively. The two logarithms are below \(9.106\) and \(13.593\), certified by positive rational exponential series. The resulting single-current bound already gives a ratio \(>18.28\). The same geometry admits a stronger disjoint-current certificate exploiting both arms of each cross-section.

Set \(z_0=1/40\) (greater than every gap value of w). In the gap use one horizontal rectangle \(|y|<b,\ |z|<w(t)\), and two vertical-sided rectangles \(|y|<w(t),\ z_0<z<b\) and its reflected counterpart. All three are high and disjoint. In the chamber flare the horizontal rectangle's z half-width from r to \(z_0\), holding y half-width b, at slope \(\nu=7/4\); keep z half-width \(z_0\) thereafter. For the other two, flare the y half-width from r to b at the same slope, and keep their z bands fixed. All supports remain disjoint (the horizontal one never exceeds \(|z|<z_0\)), stay in core high and fit with long constant chamber segments. Since \(b<B<s-d_A\), the clipping is avoided. Each unit-flux field uses the same rectangular divergence-free formulas as before, with the shifted z origin for the fixed z bands. The same normalization yields mean \(e_x\) for each; any transverse expansion has zero global mean since the expanding coordinate is symmetric.

Define
\[
 G_*=\frac4{3b}\log(1+g/(4r)),\qquad
 C_*=\frac{\nu^{-1}+\nu/3}{2b}.
\]
Then upper reciprocal energies for the horizontal current and for each of the other two currents are respectively
\[
 R_1=G_*+C_*\log(z_0/r)+\frac{1}{4bz_0},\qquad
 R_2=\frac{2b}{b-z_0}\left(G_*+C_*\log(b/r)+\frac1{4b^2}\right).
\]
The second formula differs only by replacing longitudinally unchanged transverse width \(2b\) by \(b-z_0\) in the rectangle resistance. The period-mean voltage pairs to one with each current. As the supports are disjoint, applying weighted Cauchy–Schwarz separately on them gives \(k_A\ge R_1^{-1}+2R_2^{-1}\). With \(\log(z_0/r)=\log200000<12.207\) and the other bounded logarithms inserted, the rational certificate yields
\[
         \frac{R_1^{-1}+2R_2^{-1}}{[q+(1-q)\eta]/g}>27.65.
\]
Both actual phase coefficients have full cubic invariance, so their effective tensors are scalar exactly: this same ratio holds in every direction, not only the coordinate axes. This is a fixed-contrast proof using explicit admissible fields, not a numerical PDE extrapolation or extrapolation from \(\eta\to0\).

The certificate does not say the selected thin arms survive unspecified geometric disturbances, or that the extrema of phase geometry or eight-point laws determine all texture. Run `python3 -B cubic_geometric_cut_check.py` for exact widths, clipping feasibility, distance arithmetic and the rational variational comparison. The projection and topology arguments are analytic.
