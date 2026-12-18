# Cubic matched apertures: same true cuts and opposite full-tensor information

Research draft, mathematical periodic continuum. Two smooth 3D binary
media can have identical volume fractions, full oriented normal-area
measures, six true winding-cut areas, and cubic symmetry; both phases
are connected and wind in every coordinate, and the two media are
periodically isotopic. They still show an all-direction relative
conductivity gap at least c t for small positive t, with common known
reach floor rho∼r and phase-volume discrepancy at most C t r³. Their
complete full-word statistics therefore differ in TV by at most C k t r³
for every collection of k real registered offsets at uniform origin.
This strengthens the side-matched obstruction to an isotropic response.
The relative small-gap construction uses a common low constituent
conductivity tending to zero at chosen rates; effective conductivities
also tend to zero. No fixed finite factor such as 10, fabrication
tolerance, physical validation is claimed.

## Symmetric scalar wall geometry

Work in the unit flat three-torus. Put one low wall about each
coordinate plane x_i=0, having a single circular pore at the transverse
center (1/2,1/2), invariant under reflections of all coordinates and
axis permutations. Let s=x_i/r be the scaled axial coordinate
(centered around zero) and let R_i be the radial distance to that
transverse center divided by r. Let a(s) be even, zero in a central
interval, increasing beyond it, with a(L)=1 and positive derivative
there, and plateau A>3 outside a slightly wider scaled slab. Choose
a smooth nonnegative monotone decreasing radial function zeta(v),
constant 2 far to the left, zero for v≥0, and with nonzero derivative
at its unique crossing of level 1. For a parameter profile B(s)
equal to a constant b except in the central cylinder, put

    F_i = 1-a(s) - lambda(s) zeta(R_i-B(s)).

Take the even lambda to be one on and slightly beyond |s|≤L, zero
near the far plateau, and supported where a≤A-2; then F_i≥1-A
with equality at x_i=1/2. Near the pore-axis origin zeta is constant
2, and far from the pore it is zero; the radial torus cut locus
and origin thus create no nonsmooth patch. For any different axis
x_j, F_i (i≠j) attains its minimum at x_j=1/2 when all other
coordinates are fixed, because radial distance is least there.

Take the low phase to be M_delta(F_1,F_2,F_3)≥0, where M_delta is
the convolution of max on R³ by a smooth compactly supported
even, permutation-invariant probability kernel of very small width
delta. This is a smooth, symmetric, coordinatewise nondecreasing
function, with max≤M_delta≤max+delta, and it equals any isolated
max separated by more than 2delta. Inputs more than 2delta below
the max do not affect it. The derivative weights sum to one,
by invariance under common scalar addition.

Every zero of the combined field is regular with a uniform gradient
lower bound in scaled coordinates. If only one input participates,
it is its original regular pore/slab zero. If multiple inputs
participate they are all within 3delta of zero and their axial
coordinates lie near respective wall neighborhoods. No participating
pore subtraction can be active: each pore lives with both other
coordinates near 1/2, whereas a second participating wall requires
its coordinate near zero. Thus the participating gradients are
nonzero scalar multiples of distinct coordinate axes, with
uniform lower magnitude as a crosses 1, and nonnegative
weights summing to one. Smoothness and a uniform Hessian bound
hold in scaled coordinates, including these junctions. For
sufficiently close scaled interface points, Taylor gives a
common normal chord bound C|p-q|² (the defining function is
regular at the ends and smooth along the segment); points
farther away have the same bound by |n·(p-q)|≤|p-q|. The
torus lifts at this scale are local and valid. Consequently
small scaled tangent balls on both sides are clear, giving
reach≥c r. The same estimates hold under each small smooth
pore-profile change used below.

The high phase consists of a central chamber with three
periodic pairs of protruding pore halves. It is connected:
a high point in an isolated pore chart can move transversely to
its pore axis and then axially into the chamber, since the
other walls are inactive there. Elsewhere a high point outside
all pore corrections lies in the high phase of the
smooth union of the unperforated wall fields; moving all centered
axial variables toward transverse chamber centers decreases
each unperforated field and preserves high. Introducing pore
subtractions never obstructs that path. More explicitly if a
pore correction is nonzero but other walls participate, their
coordinates would conflict as above, so the case is already
isolated or the correction irrelevant; in an isolated cylinder
the radial contraction just described gives the joining path.
The low phase consists of connected ordinary wall slabs with
one bounded pore each, joined at their intersections. Any
extra low part introduced by rounding occurs where at least
two walls nearly meet and has a monotone path increasing their
unperforated defining fields to their interior overlap; all
pore regions are distant. Thus low is also connected. Winding
in all directions follows from the straight loops identified
next.

## Exact continuum cuts and side data

Inside its own slab an isolated wall pore is a disk of
radius r f(s)≥r R_0, with f=R_0 in an open central cylinder
and min attained at s=0. Make the same mirrored pair of bumps
t psi(s±p) in all three walls for sample P, and instead t psi(s±q)
in all three walls for sample Q, with fixed even nonnegative
smooth psi of small support such that all bumps stay inside
the constant-radius cylinder and away from s=0. This is realized
by changing B(s) in the central region, where a=0 and lambda=1,
so the pore radius grows exactly by the designated t psi.
The two samples have the same integrals of f over |s|<L and
of f² over |s|<L: both add the identical two translated
profile perturbations inside the same constant-radius interval.
Pore changes of different axes have disjoint support and
leave all junctions unaffected, so volume fractions match.
Within each wall the differing oriented interface patches are
axial translates; all other pieces match. Thus the complete
oriented normal-area measures are identical. Both shapes deform
through the smooth local radial profiles to the base shape,
giving a periodic ambient isotopy.

For a phase and direction i, consider every Borel winding cut,
i.e. a subset meeting every phase loop with nonzero i winding.
The orthogonal projection is 1-Lipschitz; if a transverse
set indexes straight phase loops the projected cut covers that
set and so its Hausdorff area is at least its measure. A
plane section with exactly those phase coordinates is a
winding cut, and attains the projection bound.

For high i, use x_i=0. The high slice is exactly the aperture
disk of radius r R_0 because the other two wall fields are
inactive there and the isolated wall field agrees with its
unsmoothed value. Every one of these straight i-loops stays
high: in its own wall its pore radius is ≥r R_0, and its other
two coordinates stay near 1/2 and far from their walls. Both
have high-cut area π(rR_0)^2 in all axes.

For low i, use x_i=1/2. All three defining scalar fields along
a line in the i direction are at their minima at this slice:
for transverse walls this is the radial monotonicity, for
its own wall the far plateau is a global minimum. Hence every
low point of this slice indexes a straight low loop, and the
low slice attains the minimum. On this plane the own wall is
inactive in the low deficit calculation. The other two walls
intersect only far from their pores; their rounded overlap is
common. The two pore deficits on this slice are disjoint,
and each removes precisely 2r²∫_{-L}^{L} f(s) ds relative to
the unperforated combined wall slice. In each pore zone the
single relevant wall is active, so smoothing adds no unknown
area there. Equal first moments give all three low-cut areas
exactly equal. The straight loops in both phases also show
full coordinate winding. Perpendicular reflections and axis
permutations force the effective tensor of each sample to be
a scalar multiple of I by the cell variational symmetries.

## Local pore limit and positive scalar gap

For the insulating-low limit fix the affine load in the first
axis. Odd symmetrization about x_1=0 gives exactly the same
scaled half-cell Dirichlet trace 0 on the aperture and 1/2
on the distant face as in the [aperture capacity proof](
https://github.com/SHIN09-git/microstructure-transport-limits/blob/c6a5decd2c78174e17216f88303d05d560410bad/edge-transport/reach-power-sharpness.md).
The two transverse walls occur at scaled distance of order
R=1/(2r) from the aperture center and go to infinity.
The compactly supported half-space pore tests fit in the
high region for large R, proving the upper capacity limit.
For the lower limit, the upper high slab of axial coordinates
L<s<R contains an entire transverse box
(-(R-C),R-C)^2 centered at the pore, for a fixed sufficiently
large C (away from both transverse wall thicknesses and
rounding zones). Its zero top trace yields the uniform
scale-invariant L^6 Sobolev bound by the full box gradient
energy. On fixed scaled compact sets the other walls are
absent for all large R. Exhaust those sets using local H¹
compactness, preservation of the aperture trace and lower
semicontinuity; the part below s=L is confined to the pore.
This gives exactly the same infinite pore limits as the
single-wall model. In particular the x conductivity in the
insulating model equals r times a scaled energy E_R with a
positive finite limit. The base normal-load minimum is
unique in gradient, and local Neumann regularity gives
convergence in gradient on the compact smooth pore patches.

In the rotationally symmetric infinite base pore with transmitted
voltage ±1/2 at infinity, the Neumann boundary energy weight on
the straight cylinder is |∂_s V|²; only the axial term remains
there since normal and azimuthal derivatives vanish. It cannot
be constant on the positive central interval. Were it constant,
continuity would make ∂_s V constant there, leaving affine
trace and zero normal derivative on an open piece of cylinder.
Subtract the affine harmonic function and extend by zero across
that neighborhood. Matching zero trace and flux make the
extension weakly harmonic; unique continuation then makes
V affine in the entire connected pore, contrary to finite energy
and nonidentical end voltages. Choose p,q and a narrow
psi so their shape energy derivatives differ, including the
reflected pieces (the weight is even). This difference persists
in the rescaled finite domains by local convergence. The
perturbations of the two transverse wall pores occur at
distances of order R and have area of order one in scaled
coordinates. Their derivative contribution to the first-axis
load tends to zero: total scaled energy converges to the
infinite pore energy concentrated in the limit, so the
L² gradient energy on all parts outside a large compact
neighborhood is small in the iterated limit. On the moving
transverse cylinder patches the local high domains are fixed-size
uniform smooth Neumann charts after translation. Local
gradient estimates there bound their surface energy by C times
the energy in adjacent fixed-size neighborhoods, also escaping.
This justifies neglecting their shape variations without
assuming zero current everywhere there.

The total scaled energies of P and Q therefore differ by at least
c t for sufficiently small r,t: the compact deformation in
three pore neighborhoods has O(t) derivative and a variational
O(t²) energy remainder uniformly in R, by bounded reference
energy and completion of the square. The cubic tensor values
in the insulating model have ratio ≥1+c' t in every direction.
For fixed r,t choose one common positive eta sufficiently small
using the fixed-geometry insulating-energy convergence for
both samples. Monotonicity and an H¹ extension of a near
minimizer justify this convergence even with the rounded
junctions. The ratio remains ≥1+c'' t. Since the changed
patches have total volume at most C t r³, a common-origin
coupling gives D_k≤C k t rho³. These are finite r constructions
with constants established through scale limits, not a
numerical calibration of the minimum r or required contrast.
