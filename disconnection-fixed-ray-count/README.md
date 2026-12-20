# A convex-hull proof improves the guaranteed number of disconnection force sweeps

Research draft, author checked; not independently reviewed or experimentally validated.

In the [independent disconnection-pair model](https://github.com/SHIN09-git/microstructure-transport-limits/tree/296ac983bd4a0aa0a36ba59a5efba176d6e20cd7/disconnection-mixed-drive-identification), a single generic sweep sees the modes if all absolute projections are distinct, but the available library may be unknown. This note gives a much smaller worst-case sufficient number of fixed sweeps, by using **both** flux components. In particular it resolves the exact number for specimens with up to three effective modes under this ideal constitutive ansatz.

## Statement

At a fixed calibrated temperature, let
```
J(f)=Σ_i w_i d_i sinh(d_i·f),    w_i>0,    d_i∈ℝ²\{0},
```
with at most m distinct unoriented pairs ±d_i (identical pairs aggregated). Observe the two-component curve J(tu) for each of k distinct unoriented drive rays, with both stress and chemical-drive axes in known conjugate coordinates. Then:
- m=1 requires two rays, and any two work;
- m=2 or m=3 requires three rays, and any three work;
- m≥3, any m distinct rays suffice (the assertion repeats the m=3 boundary case). These counts are not claimed sharp for m≥4.

A ray can be supplied by any 4m exact equally spaced samples including zero, with nonzero spacing; an entire analytic curve is not essential. These are exact identification claims, not stable separation for a short noisy drive window. The model's relation and limitations with respect to [Thomas and Trelewicz's atomistic work](https://doi.org/10.1016/j.actamat.2026.122093) are stated in the preceding paper and remain in force.

## Geometry of an invisible difference spectrum

Let the signed symmetric difference of two candidate mode spectra be
```
μ=Σ_l c_l δ_(x_l),    x_l≠0,   c_l≠0,
```
obtained by taking half of each mode weight at each signed representative, subtracting the two lists and deleting zeros. Its support has ≤4m points and is centrally symmetric. The difference of fluxes on a sweep is Σ c_l x_l exp(t u·x_l). Distinct real exponentials are linearly independent; if the whole readout vanishes, every projected fiber group satisfies Σ_(u·x_l=β) c_l x_l=0. At β≠0 taking inner product with u also gives Σ c_l=0. Consequently any nonempty supporting fiber with β≠0 contains at least three distinct support points: a one-point vector can't vanish, and for two points the zero-sum coefficients would give a nonzero vector proportional to their difference. The same conclusion follows from 4m discrete samples, since after grouping at most 4m exponential nodes exp(Δt β) remain, and the sample matrix through their count is Vandermonde; unknown nodes do not affect injectivity when applied to the difference.

If the support spans a line, any drive with nonzero projection of that line reads all points separately and cannot be invisible. Thus at most one ray is invisible. If it spans the plane, its convex hull is a centrally symmetric polygon with origin in the interior. For k tested directions, both max and min supporting lines are at nonzero β; each has ≥3 support points and hence supports a distinct edge. There are at least 2k edges and 2k vertices. Each of these tested edges also contains at least one **nonvertex** support point, disjoint across all such edges. Therefore at least 4k signed support points are necessary for an invisible difference, so k≤m. This already gives sufficiency of m+1 for all m.

**The equality case with k≥3 is impossible.** If there are precisely 4k points, the hull has exactly the 2k tested edges and vertices, one nonvertex point per edge, and no interior support. On an exposed edge with exactly three points, the zero total weight and first moment imply that its two endpoint coefficients have the same sign and the middle one's sign is opposite: the middle point is a strict convex combination of the endpoints, and this spans the unique linear dependence. Traverse the polygon, so all vertices have the same sign, and all nonvertex edge points have the opposite sign. Choose a tested projection direction with top edge height H>0 and consider the largest vertex height H₂ strictly below H. Since there are ≥6 vertices and only two each on the top and bottom edges, central symmetry implies H₂≥0. Along each chain from the top edge to the bottom edge the heights of vertices are nonincreasing by convexity (a parallel line cuts the boundary in at most two points outside the two supporting edges, and the chains are the two sides of those cuts). Thus at least one adjacent edge of the top edge has its other endpoint at H₂. The interior support point of that edge has height strictly between H₂ and H, therefore positive, and no vertex anywhere has that height. All coefficients on that projected fiber have the same nonvertex sign. They cannot sum to zero, contradiction. This proves k≤m−1 for m≥k≥3 when a difference is invisible on k=m rays, which is the additional sufficiency claimed for m≥3.

## Sharp lower counts for the smallest mode libraries

With one view a mode perpendicular to the drive has identically zero readout; two different such one-mode weights or lengths are indistinguishable. With any two distinct rays choose nonparallel vectors v,w respectively perpendicular to them. The symmetric signed measure
```
(δ_v−2δ_0+δ_(−v)) * (δ_w−2δ_0+δ_(−w))
```
has four positive corner atoms ±v±w, four negative side atoms ±v and ±w, and an irrelevant zero atom. Each sign group has exactly two unoriented modes, and its transformed potential difference is (2cosh(v·f)−2)(2cosh(w·f)−2); its gradient vanishes on each specified drive. This proves the two-ray impossibility at m=2 and at m=3, even for the full response curves. At larger m, support geometry beyond the equality case is unresolved here; the general invisible-ray product from the preceding paper gives a different lower bound.

Run `python3 check.py | cmp - replay.txt` for the exact two-ray signed witness with a pair of oblique drive axes. The stress/shear and chemical/migration calibration, independent weights, no repeated effective modes, and both signed output components are hypotheses. In particular one scalar slope or a shear-normal ratio alone does not satisfy this theorem. We do not infer independent defect modes for any particular material.
