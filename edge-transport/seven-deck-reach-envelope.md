# Exact-seven gate media with reach-scale guards and independent robust gaps

Research draft. The matched seven-deck 3D gate construction can avoid
guards thinner than its minimum tube scale r. For every chosen finite
conductivity gap M and TV tolerance epsilon, choose a sufficiently
small fixed strong radius R, then r≪R and a common positive low
constituent eta. The nominal pair has reach≥c r, exact phase
volume and oriented normal-area agreement, exact full D7=0, D8≤epsilon,
six equal true Borel winding-cut areas, periodic isotopy and both
connected phases winding in all three axes. Its normal conductivity
ratio exceeds M, and also does so after **independent** two-sided
boundary-band edits of radius zeta r, for a sufficiently small
fixed zeta. Under arbitrary such edits the guaranteed phase windings
and small D8 persist, but exact volume/cuts/word/normal-area data
and absence of isolated fragments do not generally persist.
A stated width/eccentricity subclass below preserves both phase
connectivities, exact common volume and six true cuts after edits.
This is a mathematical scale-relative geometry envelope, not a
fixed-contrast unbounded ratio, measured fabrication accuracy,
or finite voxel resolution assertion.

This note keeps the exact private-mask code and repeated axial
layout of the prior seven-deck gate construction. Only the guards,
merge stripes and energy treatment change. Their shape is chosen
so that their area is of order Rr, while their *minimum thickness
and reach* are of order r (not r² or r³). A strong transported
branch still contributes order r, with a constant independent of
the chosen small R for sufficiently smaller r. This lets the
fixed number of guards be made harmless for any prescribed M by
first reducing R, without reducing their thickness below r.

## Smooth signed-distance guards, and why the cut projections remain exact

All main tubes remain circular with radius r_i(x)≤R_bar(x),
R_bar=r at the common minimum seam, R_bar=R on all merge
collars and strong cores, and R_bar smoothly flaring near the
seam as in the parent construction. Weak cores have radius r.
For guard-row tubes in an ordinary z band use a rounded stadium
elongated in z, with minor half-width r in y and major half-height
R_bar(x) in z. For guard-band tubes in an ordinary y row use the
interchanged shape. For guard/guard corners use a disk radius r.
All centers, axial shifts and compactly isolated gate stages stay
as in the seven-deck construction. The guards are common.

Here is a convenient smooth stadium dominating the actual circular
projection. At fixed x and guard-row center (y_g,z_j), set
g=R_bar-r≥0 and take the cross-section

    ((y-y_g)/r)^2 + xi((|z-z_j|-g)/r) < 1.

Choose a smooth convex nondecreasing xi equal to zero on
(-infinity,0], with xi(1)=1, xi'(1)>0 and xi(v)≤v² on
[0,1]. For example use the normalized average of (v-U)_+² with
U smoothly distributed in (0,1/4); xi(v)/v² is nondecreasing on
(0,1], giving the stated inequality. Thus this section is convex,
unconditional and smooth, contains the ordinary Minkowski stadium
(line segment of half-length g fattened by a radius-r disk),
and is contained in the strip |y-y_g|≤r and interval
|z-z_j|≤R_bar. Its transverse reach is comparable to r uniformly
even when g/r is large: near the rounded cap the gradient of
the defining function has scaled positive lower bound on the
boundary and uniformly bounded scaled Hessian; straight sides
are flat and have no nearby opposing branch except across
distance ≥c r. Smoothing at g=0 is harmless because xi is
flat at v=0. The interchanged guard is identical up to rotation.
Both have cross-sectional area at most C Rr.

Use the same clipped monotone function of **cross-sectional
signed distance divided by r** for tube scores, with positive
sign inside, identical increasing behavior near zero, and
plateaus outside a sufficiently small fixed normalized collar
(in particular already at positive distance r). These scores
are smooth near the active boundary; outside the smooth
distance collar they are flat. Cross-sectional signed distance
varies smoothly with x near the boundary and has uniform
scaled bounds since g' is bounded and g''=O(1/r), and the
family's regular scaled charts fit nearby heights. Main
circles give the same uniform bounds with min radius r.

At a y-guard center, the z-major guard's signed distance is
at least min(r,R_bar−|z-z_j|), the exact axial-center
distance of the contained ordinary stadium, including the
outside portion. Applying the plateau makes this no less
than the score of any corresponding main circle at that same
x,z, whose distance is at most R_bar−|z-z_j|. In a z-guard
band, the corner disk centered at y_g achieves
r−|z-z_g|, no less than any y-major guard score since those
guards lie within that thickness-r strip. Thus the combined
tube score still attains its maximum at a y-guard center
along each y line; the reverse statement holds along z.
All tube scores attain their axial maximum at a merge
center because circle and stadium sections are nested in
their radius or major-length parameters.

At each axial merge boundary use common horizontal and vertical
stripes as before, but let their (x,z) or (x,y) cross sections
be smooth stadiums elongated along x. Their axial half-length
d_m is fixed, whereas their transverse halfwidth is R for an
ordinary band or row and r for a guard. Choose R≪d_m and all
merge support strictly inside the flat widest-tube collar.
These stadiums are formed by the preceding template with
minor halfwidth equal to that stripe's transverse halfwidth.
Use the same clipped signed-distance-over-r scores. Along
their transverse centers, the signed distance is exactly
min(transverse halfwidth, d_m−|x-m|): containment of the
ordinary stadium gives the lower bound, and the bounding
rectangle gives the reverse; past the axial end the
distance is the distance to the tip. Thus after clipping,
the maximal horizontal/vertical stripe score along a
transverse line is independent of whether it is observed
at an ordinary or a guard center. Their fields also attain
the axial maximum at x=m. One can see the latter by
unconditional convexity: all inner/outer signed-distance
level sets of these convex stadiums remain coordinate
monotone. The finite stripe and tube score families are
disjoint within each active class; combine the three class
maxima by the fixed-width monotone smooth maximum as before.

In the merge region the tube scores have zero x derivative,
the horizontal and vertical scores have concordant x signs,
and any active horizontal score and tube score have concordant
z signs, in the corresponding z-band. The analogous y statement
holds for vertical scores. These are radial/coordinate
monotonicities about the same active centers, so active gradient
components cannot cancel. At least one near-zero active score
has norm≥c/r and its gradient is given nonzero weight, with
sum of weights one; quantitatively alignment yields a uniform
combined bound ≥c'/r. Scaled Hessians are ≤C/r², including
the fixed-width smoothing of normalized scores. Off the
merge only the regular local tube field is active at a
zero. The normal chord bound in local lifted charts and the
far-point distance bound therefore give uniform reach≥c r.
The interface area is O(1) for this fixed finite layout:
all cross-section perimeters are O(R+r), profiles have bounded
slope, and the merge stripes have fixed finite axial extents.
All amended gate regions are isolated; the statistical and
side-area arguments of the seven-deck gate construction are
unchanged.

Thus the same six **true** minimum cuts hold by straight-loop
projection. High x at the common seam contains the minimum
tube footprints; high y and z are at slices away from all
tube-row/stripe or -band supports respectively. Low x at any
merge center and low y/z at guard centers use the pointwise
high-score maximizing slices just proved. All six slices
coincide in area between the samples. Nominal both-phase
connectedness and coordinate winding follow from the common
merge grid and from the connected complementary gap slices,
as in the nominal layout. Uniform reach here is stated only
for the nominal family and for the regular subclass below.

## Continuum tests in the independent signed-band envelope

Allow arbitrary independent H_A',H_B' satisfying erosion and
dilation of their own nominal high phases by at most zeta r.
The small fixed zeta is chosen so the following protected
trial spaces fit. For A use a chain of all-strong branches,
one in each axial macro-cell, joined along a smooth path in
the appropriate common horizontal merge stripe. Its wide
sections and joins can carry a disk of radius comparable
to R; their paths have bounded slopes because there are
finitely many chambers, fixed axial transfer denominators,
and bounded lateral travel. Their total resistance cost is
O_R(1) (or O(R^-2) with the fixed merge widths). At each
short common flare use a fixed small fraction of the
nominal tube radius, and at other points the connecting
inner tube. The resulting support has distance at least
c r from the nominal wall because the radius profiles and
center slopes are bounded. It stays in A's eroded high phase.
The unit Piola flux has energy ≤C/r+C_R: the only
r-singular cost is the finite number of smooth concentric
flares, with integral ∫dx/(r²+x²)≤pi/r, uniform slopes and
constants independent of R. By taking r sufficiently smaller
after R is fixed, this gives K_A',xx≥c r with c independent
of the chosen small R.

For B put each row's axial-cell voltage rise in the center
of one of its weak cores, staying a fixed distance from
its radius transitions. Glue the row potentials with fixed
transverse cutoffs to a common affine-periodic background
depending on x only, with common constant plateau through
every merge. All enlarged main tubes are inside their
cutoffs for small r; their only high gradient lies in
enlarged weak disks of area O(r²). The background voltage
slope is bounded by fixed gate/merge spacings, independent
of R. Within the guard supports the test equals that
background except where the common merge plateau makes all
gradients zero. The cutoffs can avoid all guards outside
merges because row/band centers are distinct. Enlarging
the guards by zeta r adds only O(Rr) area per guard: one
dimension remains O(r), major extent O(R). All extra
merge regions stay in zero gradient. The global test
gradient in the low phase is bounded by a constant C_R
allowed to depend on the transverse cutoffs, hence

    K_B',xx <= C_N r² + C_N R r + C_R eta.

Here C_N depends on the fixed counts and axial spacings
but not on the final choices of R,r, while the first two
terms deliberately avoid the large transverse-cutoff derivative
inside high. Pick R small enough that C_N R is negligible
against c/M, then r small within that R, and eta≪r/C_R
(e.g. eta≤r²/(1+C_R)); the ratio is then >M.
All proof uses the continuum cell problem and admissible
fields even after worst-case independent signed-band edits.

The nominal straight-loop indexing sets have positive
interior margins on some loops for every phase and axis,
at least c' r, so they preserve those representative
windings under small zeta. Existing common low cores and
merge stripes lie far from the moving sections. The
boundary band volume is O(r) by the prior nominal reach
and area bound. The perturbed word-TV discrepancy,
including D8, is therefore at most the nominal discrepancy
plus C k r by common-origin coupling. The nominal label difference is O(R²) by the finitely many changing
circular gate sections. First choose R small for epsilon and then
take r small enough for the O(r) signed-band changes. No transfer of exact D7 is inferred.

## A regular cut-preserving subclass of the perturbations

Keep guards, merge fields and each minimum seam exactly
protected. Within gate interiors independently amend each
main circular section radius a(x) to a'(x) and move its
center by d=(d_y,d_z), with changes O(zeta r) and scaled
first/second derivative bounds ensuring the regular charts.
Require pointwise

    r+|d| <= a' <= R_bar - |d|.

The old minimum circular core is then contained in every
amended section, and tube projections in y and z stay
inside the respective saturated guard footprints. More
precisely the signed score at a fixed z is no larger than
f((R_bar−|z-z_j|)/r) where f is the clipped distance
score, since a'−|z−z_j−d_z| ≤ R_bar−|z−z_j| by the
displayed condition; the y statement is identical.
Amendments leave tube supports disjoint and their merge
connections unchanged. Impose one independent equality per
specimen, Σ_{rows}∫[(a')²-a²]dx=0 over changes, to
preserve exact volume; tube sections are circular and are
away from all smoothing merges. Nontrivial width/centering
edits are possible because weak sections can widen and
strong ones can narrow; changes can be balanced with
disjoint supports.

High x retains the common minimal straight-core cut;
high y/z retain the common merge slice cuts. Low x at a
protected merge center remains the saturated high projection
(the containing original wide disk dominates each modified
circle by the stated pointwise containment). Low y/z still
use the saturated guard-center slices as proved. Thus both specimens retain exact common volume and
all six true areas. Main tubes remain connected to
their merge stripes, guards unchanged, and the low
region can move to ordinary gaps in z because every tube
footprint remains in its own band; a small smooth
center shift may also be regarded as an ambient
deformation inside its disjoint collar. Both phases
remain connected and wind all axes. Graph smoothness
and scaled derivative estimates give comparable reach.
No coincidence of derivative histograms, higher
word laws or microscopic manufacturing statistics
is imposed on this independent subclass.
