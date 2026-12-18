# Matched cuts and phase fractions do not remove the high-order statistics obstruction

Research draft. In a 3D flat torus one can preserve exact phase volume,
both phases connected and winding in all three directions, all six
continuum Borel winding-cut areas, and the full oriented interface
normal-area measure, while retaining the
[localized-aperture full-word lower order](
https://github.com/SHIN09-git/microstructure-transport-limits/blob/c6a5decd2c78174e17216f88303d05d560410bad/edge-transport/reach-power-sharpness.md).
The two interfaces are periodically isotopic and have known common
reach floor rho∼r. At a sufficiently small common low conductivity
relative to r and the perturbation size t, the two x conductivities
differ relatively by at least c t, although their phase discrepancy is
at most C t rho³. Therefore D_k≤C k t rho³ for full word laws and every
real offset tuple, despite all matching side data. For any fixed
positive word-TV tolerance, the order needed to exclude relative
epsilon ambiguity is at least of order rho^-3 epsilon^-1 by
choosing t∼epsilon. This is a small-error obstruction in one
direction under jointly high contrast, not a tenfold ratio, finite
contrast lower bound, or manufacturing experiment.

## Exact geometry and the six cuts

Take the previous infinite wall pore profile in scaled coordinates,
now flat along a cylindrical throat near s=x/r=0. Specifically use
a smooth even axial function a(s), equal to zero on a fixed central
interval and strictly increasing up to the crossing a(L)=1 for
s>0 (outside the central interval); take a constant a_max>1
farther out. In the pore region define low by a(s)+zeta(|z|-b)≤1,
where z=(y,z_t)/r and one chooses zeta as in the earlier aperture
model (here z_t denotes the last physical coordinate). Within
|s|≤L the high pore is a disk with radial profile f(s)≥R_0>0,
and f is exactly R_0 on the central cylinder. Near the rim the
level-set description joins the flat wall smoothly. Outside
|x|≤Lr there is no wall contribution.

Add a common, far-away low straight conduit with transverse center
(y_0,z_0)=(1/2,1/2). Outside the wall this low conduit has disk
fiber radius r g(x/r), g≥R_c>0, constant R_c away from the
wall; inside the wall it lies wholly in the existing low phase.
A smooth junction with the wall is realized in this far-away chart
by taking the low region to satisfy a(x/r)-xi(|v|)≤1, where
v is centered scaled transverse coordinate and xi is a smooth
nonnegative decreasing radial cutoff supported in a fixed disk,
with xi strictly decreasing at all positive levels met by
a(s)-1 when outside the slab, and xi(R_c)=a_max-1.
Choose xi constant sufficiently large near radius zero. Thus
the junction surface meets the flat wall smoothly where xi
vanishes; if a'(s)=0 on a level, xi'≠0 there. The aperture and
conduit charts are separated by a fixed physical distance; both
coincide with the same full wall between them. These level-set
descriptions, the two flat faces and the constant-radius
conduit have uniform scaled regular defining functions, whose
Taylor normal-chord bound proves common reach≥c r as in the
earlier aperture proof. The perturbations below are confined
to the cylindrical pore zone, and the same reach argument works
uniformly for all small t.

Choose p,q in the positive side of the central cylinder and
disjoint equal smooth translated bumps psi supported in small
intervals away from zero and the two ends. The two pore profiles
are f(s)+t[psi(s-p)+psi(s+p)] and f(s)+t[psi(s-q)+psi(s+q)],
with psi nonnegative and even. In each case the same two
congruent expansions are placed inside the straight radius-R_0
region. Consequently ∫ f_t(s) ds and ∫ f_t(s)^2 ds are exactly
equal between profiles (over |s|<L). The minimum pore radius is
unchanged and attained at s=0, and the full oriented normal-area
measures agree: outside the modified straight regions the
surfaces agree, and the new wall pieces on those regions are
axial translates with identical outward normals. The second
radial moment identity gives equal total phase volume. The
two shapes are deformable to the same base shape by decreasing
their respective bumps to zero, with a local radial normal
extension of the smooth deformation, hence periodically isotopic.

For a given phase, define the area cut in direction i as the infimum
of Hausdorff area over Borel subsets of that phase which meet every
loop in it having nonzero i winding. The following proof treats
curved cuts as well as flat cuts: whenever all transverse coordinates
in a set S index closed straight lines in the phase, every cut
projects onto S, and the orthogonal torus projection is 1-Lipschitz.
If a flat slice intersects the phase in exactly those indexing
coordinates, it attains the bound, since every such winding loop
meets the slice.

* High x cut: disk π(rR_0)^2 at x=0, all its lines high through
  pore and away from the distant conduit. Low x cut: disk
  π(rR_c)^2 at x=1/2, all its lines low through the common conduit
  and far from the pore. These are independent of t and of p or q.
* High y cut at y=y_0 and high z_t cut at z_t=z_0 are common.
  Inside the slab these slices contain no high pore. Outside the
  slab, at the chosen center coordinate the low tube disk is
  maximal along each parallel line; any point high at that slice
  therefore indexes a wholly high straight loop. The cut areas
  are independent of the pore profile.
* Low y cut at y=0 and low z_t cut at z_t=0 have area
  2Lr-2r²∫_{-L}^{L} f_t(s) ds each. Outside the slab the slice
  misses the distant low conduit. Inside, the pore distance along
  each parallel line has minimum at the chosen slice, so any low
  point in that slice indexes a wholly low straight loop.
  The first radial moment identity gives equality.

These give all six true continuum areas, not just digital cuts.
Each phase is connected: outside the slab, the high fibers are
transverse tori minus one disk and the low fibers one disk;
inside the slab they are one pore disk and its connected
complement, and both axial cores connect the exterior fibers.
All three winding directions follow from the nonempty straight
line families just described. Exact area formulas are unchanged
by the rounding at the wall-conduit junction, since outside
the slab its fibers remain disks and all modified coordinates
are far from the pore.

## The far-away low conduit does not change the limiting pore model

At low conductivity zero, use the odd normal-load half-cell
description in the earlier aperture proof. On scaling by r,
the common additional conduit and its junction tend to infinity
in the transverse direction. The compact test functions of the
infinite pore problem therefore remain admissible for all
sufficiently large scaled cells, giving the same upper capacity
limit. For the lower limit, discard a fixed scaled transverse
disk D_B containing the entire additional conduit and junction.
The upper slab (L,R) crossed with the transverse periodic torus
minus this disk is entirely high. It has a uniform critical
Sobolev estimate at zero top trace: fill the transverse disk
slice by slice with a linear extension from an annulus
preserving constants and bounded in L² and in the gradient
seminorm. Such an extension is obtained by radial reflection in
an inner collar and cutoff to the annulus mean, using the
annulus Poincare inequality; it commutes with the axial weak
derivative by linear L² boundedness and preserves the zero top
trace. Apply the full-slab uniform Sobolev estimate to that
extension. On each fixed local region the moving excluded disk
is absent for large R. Thus the same local compactness, limiting
L^6 bound above the slab, fixed aperture trace and lower
semicontinuity yield the infinite-pore lower limit. The high part
below L is within the fixed pore charts. In particular the two
cylindrical bump configurations can be compared against the common
infinite rotationally symmetric pore, not against a material
with a periodic lattice of through-low tubes near the aperture.

## Nonconstant boundary weight gives a strict matched-profile gap

Let V be the finite-energy normal-load voltage of the common
infinite pore, with asymptotic voltages ±1/2 in the two ends
and zero normal flux on the wall. Rotational invariance and
uniqueness give cylindrical symmetry; oddness in s follows
from reflection. Along the straight cylinder of radius R_0
its boundary energy density is |∂_s V|²: the radial derivative
vanishes by insulation and azimuthal variation vanishes by
symmetry. This is not constant on the positive central
cylinder interval. Otherwise continuity would make ∂_s V
constant there, so V has an affine trace in s and zero normal
derivative. Subtract the affine harmonic potential and extend
the zero difference across an open cylinder patch. The extension
is weak harmonic (both trace and flux vanish), hence harmonic,
and unique continuation would then make V affine on the entire
connected pore. Finite energy at infinity and differing end
voltages rule this out.

Consequently choose p,q and the common narrow mirrored bump
shape so that the wall integral of |∂_s V|² times the outward
normal displacement is strictly different for the two placements.
The function is continuous on the smooth cylindrical boundary,
so positive-width bumps suffice. The difference persists for
the rescaled finite periodic minimizers by local Neumann
gradient convergence, as in the compact aperture proof. The
compact flow and bounded pore energy give a uniform O(t²)
variational shape remainder by completing the square. Thus
for sufficiently small r,t the two degenerate normal energies
are comparable to r and differ by at least c t r. For each
r,t take a common positive low conductivity sufficiently small
by the same fixed-geometry insulating limit; the relative
difference remains at least c' t. The coupling of all word
laws with a common origin gives D_k≤k Delta with Delta≤C t r³.

A separate robustness consequence concerns transport only: each
sample can be modified independently by o(t r³) phase volume
while retaining a fixed comparable reach floor, and the
[linear volume stability bound](https://github.com/SHIN09-git/microstructure-transport-limits/blob/f71346bf53ebd9a7e0b7dcb26c454c643fa8264b/edge-transport/linear-volume-stability.md)
keeps a strict relative normal gap. Winding is then preserved
by the stability proof's phase map when the volume errors are
small relative to the reach scale. Exact cut and normal-area
matching under these *arbitrary* independent edits is not
asserted, and no physical manufacturing tolerance is established.
