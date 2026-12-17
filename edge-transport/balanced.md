# Balanced three-dimensional specimens with two connected phases and opposed edge tolerances

Research draft, not peer reviewed. This construction strengthens the [rounded-edge model](rounding.md) in one direction only: both phases now remain connected and wind in both specimens, and the phase fractions and full two-point tables agree exactly. The comparison is asymptotic and the smallest features are subvoxel. This is not the original finite M3 same-cut voxel pair.

## Result

Let $\Omega$ be the period-2 cubic checkerboard in $\mathbb R^3$, with cube size one, local phase coefficients $1,\eta$ and high mask given by even coordinate-sum parity. For every sufficiently small $\eta>0$ there are two explicitly described periodic continuum masks $A_\eta,B_\eta$ with:

1. equal phase volumes $1/2$, cubic symmetry, and **each phase of each mask connected in the periodic lift**, including winding by one full period in each axial direction;
2. exactly equal ordered two-point laws at **every** real displacement;
3. the same unit-capacity coarse contact graph in each phase (its minimum axial winding-edge cut is $8$), for the one-link-per-original-edge convention defined below;
4. for every integer $K\ge1$,
$$ D_K(A_\eta,B_\eta)\le
             \frac{\pi\kappa^2}{2}\,K \eta^2(1-2\eta^2)^3,\qquad \kappa=1/8; \tag{1} $$
5. scalar conductivities with the asymptotics
$$ k_{A_\eta}\sim\frac{\pi}{2\log(1/\eta)},\qquad
   k_{B_\eta}\sim\frac{8}{\pi}\eta\log(1/\eta),\qquad
   \frac{k_{A_\eta}}{k_{B_\eta}}
        \sim \frac{\pi^2}{16\eta\log^2(1/\eta)}. \tag{2} $$

All coefficients concern the periodic continuum cell problem. The comparison is for $\eta\downarrow0$, not an optimized finite-scale guarantee. Its purpose is to separate reports of phase abundance, low-order statistics and the **existence** of connected channels from the ability of the channels to carry current.

## 1. Geometry and exact volumes

Every unit lattice edge of the checkerboard is alternating. Around each take the tapered tube of radius $R(t)=\kappa\min(t,1-t)$, as in the cubic contact theorem; $t\in(0,1)$ is distance from one end. The tubes are disjoint. Put $\lambda=\eta$, $h=\eta^2$. In $B_\eta$ replace the core $r<\lambda R(t)$ by **low** phase except on the central interval $|t-1/2|<h$, where the core is **high**. We assume $0<\eta\le1/4$ so this interval is short and the following compensation fits.

The volume of a full core per unit edge is $V=\pi\kappa^2\lambda^2/12$. The volume fraction of the core in the central interval is $f=1-(1-2h)^3$, by integration of $\min(t,1-t)^2$. Thus each modified core initially removes high volume $V(1/2-f)$, positive for $h\le1/16$. Compensate on each original shared face by adding a high hemisphere centred at the face centre, protruding into the nominal low cube. Take
$$ \rho^3=\frac{\kappa^2\lambda^2}{8}(1/2-f). \tag{3} $$
Its volume $(2\pi/3)\rho^3=V(1/2-f)$. There are $3L^3$ faces and $3L^3$ edges, so the total high fraction is exactly half. The radius $\rho<1/8$; the hemispheres are mutually disjoint and separated from the tubes. They do not affect any original edge near its contact.

Define $A_\eta(x)=1-B_\eta(x+e_x)$ as a statement about binary labels. The shift by one cube interchanges the nominal checkerboard colours. Thus outside the changed regions $A_\eta$ and $B_\eta$ have the same nominal label; on the inner cores the former is high except on the central interval, and its hemispheres are removed from the nominal high side of each face. Each rule is invariant under permutations and coordinate reflections about the centre of a reference voxel (for $A_\eta$ one can use the translated centre). Hence each conductivity tensor is scalar. The phases and contact laws are defined by interior regions; changing values on interfaces has no measure effect.

Count the disagreement set exactly. On each inner core they differ everywhere, while on every face their two hemispherical edits lie on opposite sides. Outside the cores and hemispheres there is no disagreement. After division by $L^3$, the disagreeing fraction is
$$ 3V+6V(1/2-f)
    = \frac{\pi\kappa^2}{2}\lambda^2(1-2h)^3. \tag{4} $$
Couple all sampled labels at the same origin; a word can differ only if at least one of the $K$ offsets hits the disagreement set. This proves (1) for arbitrary real offsets, no lattice approximation. For any ordered pair of points in a stationary law with marginal $1/2$, the two equal-label probabilities coincide and the two unequal-label probabilities coincide. Complementing both labels therefore preserves the whole ordered pair law exactly. The extra translation has no effect on the law. This proves the two-point claim independently of (1).

## 2. What is matched topologically

For either phase each retained nominal cube interior remains connected. Here are useful details for the corner/face edits. The cube exterior to all outer tubes, with face-centre half-balls of radius at most $1/8$ removed, is connected to its central box $[1/4,3/4]^3$. For a point outside this box, join it by a segment to the point obtained by clamping each coordinate to the box.

- It cannot enter a face-centre ball. If the initial normal distance to that face is $\ge1/8$, it stays so. Otherwise the normal distance increases; a transverse coordinate outside $[1/4,3/4]$ stays at least $1/4$ from the face centre, and if both transverse coordinates were inside then they are unchanged.
- It cannot enter an edge tube. If one inward transverse coordinate already exceeds $1/4$, it stays at least $1/4$. Otherwise the clamped inward transverse coordinates are both $1/4$. Project onto the initial transverse radial unit vector: the starting projection exceeds the tapered radius, the target projection is at least $1/4$, and the tapered radius is bounded above along this segment by the affine branch of $\kappa\min(t,1-t)$ active at the start.

Points in the nominal phase between the core and the outer tube can move radially outward within their quadrant. Points of that phase in an edited core connect to its two matching nominal quadrants via any cross section in their open axial interval. Any added hemisphere is attached across a central face to a same-phase cube. Consequently there are no additional isolated components.

Each original unit edge permits **both** colours to cross between its respective opposite nominal voxel pair: one through the central interval, and the other outside it. In the lift the available displacements for each colour are all $\pm e_i\pm e_j$, $i\ne j$, generating the parity sublattice for that colour. Thus each colour is connected and admits a path with displacement $2e_i$ for every $i$.

The coarse graph used here keeps the nominal same-colour voxel centres and, for each original unit edge, puts **one** link between its opposite pair if such a phase crossing is present in its tube. It ignores the axial extent and radius of the crossing, and does not count two axial subintervals as two links. This graph, including all physical wrap displacements, is identical in the two masks per colour. In an even period $L$, the minimum number of coarse links to destroy every nonzero $x$ winding is $2L^2$. A seam crosses $2L^2$ links (four increasing-$x$ directions, $L^2/2$ same-colour centres on a transverse layer). Conversely for each of those four step types, the $L^2/2$ periodic cycles produced by repeating that step are edge-disjoint, including between types, and have nonzero $x$ winding. The same calculation holds for either other axis. In period 2 the number is eight; parallel quotient links with different physical displacements are not collapsed. This equality is **not** a claim about a six-neighbour voxel cut of the edited continuum masks, or about matching bottleneck cross-sectional areas.


## 3. The changes preserving connectivity do not erase the response gap

Write $k_{\rm gap}$ and $k_{\rm bridge}$ for the unbalanced all-gap/all-bridge responses with the same $\lambda=\eta$, before short axial reversals and hemispheres. Apply the rounded-edge theorem with $G(e)=2$ for unit $e$ in the cubic checkerboard. This gives the two expressions in (2) for the two **pre**-edit responses.

**Upper and lower for $B_\eta$.** It is a high-phase enlargement of the all-gap mask, so $k_{B_\eta}\ge k_{\rm gap}$. Use the explicit all-gap test potential from the rounded-edge proof to bound $k_{B_\eta}$ from above. The exterior field away from tubes and lattice vertices has a bounded gradient independent of $\eta,\lambda$ for this fixed mask and fixed input affine centre values. Thus changing the hemispheres costs $O(\lambda^2)$ in additional trial energy. In the inner disk of each tube the gap trial uses the fixed radial power $\sqrt3/s$ with outer amplitude at most $|\Delta|$. Its **unweighted** energy per unit length, including the axial taper variation, is bounded independently of $\eta$ and $\lambda$: the actual disk energy is bounded by $(2/\sqrt3)\Delta^2$, and the additional axial energy by a fixed multiple times $\lambda^2 R'^2$ (or just a constant). Thus replacing the coefficient there on an interval of length $2h$ costs $O(h)$ in the new energy. The trial upper bound differs by $O(h+\lambda^2)=O(\eta^2)$ from its original analytical upper bound, which was asymptotically $k_{\rm gap}$. This proves $k_{B_\eta}\sim k_{\rm gap}$ without using the true minimizer's unknown derivatives at a contact.

**Lower and upper for $A_\eta$.** It is a high-phase reduction of the all-bridge mask, so $k_{A_\eta}\le k_{\rm bridge}$. To lower-bound it, disregard the core-energy proof on every central interval of length $2h$; on the remaining fraction of each unit edge the standard bridge admittance calculation still applies. To compare outer arc traces to nominal high cube averages, restrict the retained high-cube domain $D$ of the contact theorem further by removing fixed half-balls of radius $1/8$ at the centres of all six faces. Call this $D^\sharp$. It is unchanged high material in $A_\eta$. The $R$ to $2R$ trace annuli along all edges avoid those balls.

For clarity, the trace proof does not assume that removing a face ball preserves star-shapedness with respect to the whole central subcube. The part of $D^\sharp$ at distance at least $1/8$ from its vertices is a fixed connected Lipschitz domain: the clamp segment just described connects to the inner box without decreasing the distance to the vertex set, and outside the tips the finitely many conical, spherical and planar boundary pieces meet transversely or in Lipschitz graphs. The two formulas for the taper meet as a Lipschitz graph at $t=1/2$; the removed vertex spheres cut the radial cones transversely. Ordinary Poincaré on that fixed domain, and the same one-dimensional Hardy inequality near each vertex (where the half-balls are absent), give (14)--(15) of the contact theorem with constants independent of $\eta$. There are no face-contraction comparisons for this checkerboard.

Let $\Delta_j$ be the difference of those two high cube means for edge $j$. They are an admissible affine assignment, so $\sum_j\Delta_j^2\ge L^3G(e)$. Equation (16) of the contact theorem, restricted to the unspoiled axial intervals and using the energy in $D^\sharp$, now bounds the squared mismatch of the traces with the constants $\Delta_j$. On those intervals the length norm of the constants is $(1-2h)\sum_j\Delta_j^2$. Completing the square with the bridge-local lower coefficient $\alpha_-$ thus gives
$$
 k_{A_\eta}\ \ge\ \frac{(1-2h)\alpha_- G(e)}{1+C\alpha_-}. \tag{5}
$$
For $\lambda=\eta$ we have $\alpha_-\sim (\pi/4)/\log(1/\eta)$ and $h\to0$. Equations (3)--(4) of the rounded-edge theorem and (5) prove $k_{A_\eta}\sim k_{\rm bridge}$. No reciprocity in dimension three, equality of the edited pictures, or weak-contrast expansion is used.

The two masks can therefore be ambiguous to a conductivity predictor even given exact phase fractions, exact ordered pair laws, and the phase winding information specified above. Giving the full noisy higher-order observation $T_K(A_\eta)$ with allowed total-variation radius equal to (1) also makes both truths feasible. In that latter observation model any deterministic positive estimate incurs worst multiplicative error at least $\sqrt{k_{A_\eta}/k_{B_\eta}}$. The exact higher-order tables need **not** agree. The small contact radius $O(\eta)$, short contact interval $O(\eta^2)$, and face bulges $O(\eta^{2/3})$ are design parameters of this construction, not verified anticracking or sensor requirements for real specimens.

Run `python3 -B balanced_check.py` for rational volume bookkeeping, winding cuts checked on explicit multigraph cycles, and the two-point complement identity on finite counts. The checker does not solve the continuum variational problem or simulate material deformation.
