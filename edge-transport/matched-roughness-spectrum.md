# Matched local roughness, true cuts and volume can hide a fixed-contrast gap

Research draft, periodic 3D continuum. At any fixed two distinct positive
constituent conductivities, there are two periodic smooth slabs with
common reach bounded away from zero, the same volume, all six true
continuum winding-cut areas, the same whole oriented interface normal-area
measure, periodic isotopy, and every registered first-order
shape observation of the same flat reference. Their normal
conductivities differ by order Delta^(5/4), where Delta is their mutual
phase-volume discrepancy. The two phases in each sample are connected
and wind in both tangential directions, but **neither** winds in the
normal direction; the normal two cuts are trivially zero. This is
a small-gap fixed-contrast result, not a replacement for the
3D triple-winding high-contrast constructions or a large ratio,
manufacturing, or data-acquisition claim. Full phase word-law TV
at length k is at most k Delta by same-origin coupling.

## Equal side measurements by exchanging a pair separation

Use axial coordinate s and transverse coordinates (y,z). Start from a
high slab 0<s<p. Let psi be a fixed smooth positive radial bump monotonically
decreasing in radius on its compact support (e.g. inside the unit
disk). At scale ell place one bump of amplitude t at a common
transverse origin well inside a fundamental chart, and a second
identical bump translated collinearly along y by a ell in sample A
or b ell in sample B. Fix b>a>2 beyond the support diameters,
and choose b-a also larger than those diameters. The bumps have
a common central z coordinate. To both profiles add the same
constant negative shift equal to their mean positive height,
so the total upper-face displacement has mean zero. This keeps
the common volume exactly p. The two height/slope pieces are
translated copies and untouched flat-face area is equal, so
their full oriented normal-area measures agree. Their exact
reference-weighted observations agree, since all the flat reference
weights are constant on the changed upper face collar and both
profiles have mean zero. Their mutual discrepancy is
2 t ell² ∫psi, by the disjoint support of the two alternate
second-bump locations; their discrepancy from the flat reference
also agrees. Choosing t proportional to ell² with sufficiently
small proportionality keeps bounded graph curvature and gives
a common reach floor, by the two-sided normal chord bound.
Smooth periodic height interpolation gives an ambient isotopy.

The true cuts use the area projection lower bound from closed
straight winding loops, with plane sections attaining it.
Write f(y,z) for upper slab graph height and p_min for its
minimum (constant away from bumps). High y and high z straight
loops are exactly available below p_min over each applicable
transverse slice, because one can choose a y plane, respectively
a z plane, entirely outside both bump supports. Those very
planes realize the two high cut areas p_min. For low y, project
onto (s,z): the straight low loops correspond to
s>max_y f(y,z), and that maximum occurs simultaneously for all z
at the y coordinate of the common first-bump center, since the
identical bumps are disjoint in y and both centered in z.
Thus the low y cut is ∫[1-max_y f] dz, the same for both.
For low z use the common central z plane. The maxima over z occur
there for every y, and the integral of max_z f over y agrees
because the two y-sections of the bumps are disjoint translates.
The plane realizes the same low z cut; projection bounds all
curved Borel cuts below by that area. No normal winding loops
exist in either phase of the graph slab, so the empty cut
works for those two directions. High and low are connected
periodic slabs and have the stated tangential windings.

## The half-order shape spectrum sees the separation

For the normal conductivity use the exact flat-layer reference
mode cost from the roughness impedance calculation: its leading
gain over the flat harmonic H is a positive constant
H²(1-eta)²/[eta(1+eta)] times Σ_{k≠0}|k| |u_hat(k)|².
More precisely the impedance multiplier is
(1+eta^(-1))/D_(eta^(-1))(|k|)=1+O(exp(-c|k|)),
and the actual correction differs from that reference quadratic
by a multiplicative 1+O(t/ell) via the vertical map with a
cutoff of width ell. These estimates are for each sample with
the same flat coefficient, so one needs a genuine leading
difference, not merely two similar upper bounds.

The periodic half-order quadratic form has its standard
periodized kernel proportional to
Σ_{j∈Z²} |y-z+j|^-3 on differences; its multiplier |k|
can be checked by periodizing the Euclidean difference kernel
and computing the integral of 1-cos(k·h).
The two single-bump self interactions agree by translation.
The cross term of disjoint nonnegative bumps is a negative
multiple of the integral of their two heights against the kernel:
both differences cannot be nonzero at the same point, so the
bilinear kernel gives exactly this sign. The principal j=0
cross term at separation a ell has magnitude proportional to

    t² ell · ∫∫ psi(x) psi(z) / |a e_y + x-z|³ dx dz.

At separation b ell this same positive integral is strictly
smaller: all pairs have positive longitudinal separation and
the distance is pointwise increasing in the shift beyond the
support diameter. Other periodic images are bounded on the
construction neighborhood and contribute O(t² ell^4). Thus
the larger-separation half-order energy exceeds the smaller
one by a fixed positive multiple of t² ell to leading order.
Each full half-order energy is O(t² ell), e.g. from
||u||_2||grad u||_2 for the two localized bumps (constant
components are ignored by the norm). The finite-wavelength
exponential impedance adjustment is O(t² ell^4), since every
nonzero Fourier coefficient has magnitude at most C t ell²
and Σ |k| exp(-c|k|) is finite. The multiplicative map error
adds only o(t² ell) to either energy when t/ell→0.
Consequently the larger separation has strictly larger
normal conductivity by order t² ell for small ell and fixed
contrast. Set t proportional to ell²: Delta is proportional
to ell^4 and t² ell is proportional to Delta^(5/4).
The sign is analytical; it is not inferred from a local
histogram or unverified numerical comparison.
