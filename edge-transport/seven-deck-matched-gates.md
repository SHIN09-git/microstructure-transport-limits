# Exact seven-point data, matching six cuts, and unbounded 3D transport separation

Research draft. For any finite M and any epsilon>0 there is a
pair of smooth two-phase 3D periodic media whose full binary
word laws agree exactly at **all real offset tuples of length
at most seven**, while their full eight-point laws differ in TV
by at most epsilon and K_A,xx/K_B,xx>M. Phase volumes and full
oriented interface normal-area measures match exactly. Each
phase in each specimen is connected and winds in every axis;
all six actual continuum Hausdorff-area winding cuts match.
The two shapes are periodically isotopic with positive reach
for each fixed pair. A common positive but design-dependent
low constituent is used; to grow M this example uses jointly
large contrast and thin common guards. This is a finite
analytical geometry, not a finite voxel count or practical
manufacturing, fixed-contrast, or robust-reach claim.

The statistical mechanism extends the earlier
[planar private-mask scheme](
https://github.com/SHIN09-git/square-lattice-seven-site-bound/blob/3a046fa9c25015c304639a0dca0393ad9658b623/five-deck-percolation/README.md)
to three independent translation parities and four roles.
Geometrically it is a periodic sequence of the straight
multirow matched-cut chambers; the new axial repetition
permits independent parity in the transport coordinate.
The straight rows need not themselves switch identity; a
common wide layer at each axial macro boundary lets a
single high-conductivity *test flow* change row when required.

## Four private roles on a 3D periodic macro grid

Use macro indices i∈Z/30 (y), j∈Z/6 (z), k∈Z/6 (x).
Signs and private values for sample c=0,1 are

    X=(-1)^i,   Y=(-1)^j,   Z=(-1)^k,   D=(-1)^(i+j+k+c),
    U=i mod 3, V=j mod 3,   W=k mod 3,  T=i mod 5.

The three free signs and four private values are jointly
independent uniform under the macro translation, by CRT.
There are four roles with pair (S,private) equal to
(X,U),(Y,V),(Z,W),(D,T) and respective moduli 3,3,3,5.
Each transverse macro-cell (i,j) has a straight main tube
for every target quadruple (a_X,a_Y,a_Z,a_D) with product +1
and every quadruple of row indices l for the corresponding
four moduli. This is 8·135=1080 main tube axes per
transverse macro-cell. Assign a distinct y-axis location to
each row type within the i cell, repeated in the z bands
j. A physical row keeps its axis through the six axial
macro-cells. Within each axial macro-cell it encounters
eight disjoint successive gate intervals: detector then
carrier for each role, completely away from the wide
merge collars and a common short minimum seam.

For a role with row l, target a and private value P, a
detector is strong iff P=l, and the carrier is strong iff

    (P=l and S=a) or (P=l+1 mod p and S=-a).

Hence both are strong iff P=l and S=a. For c=0 in each
macro triple (i,j,k) precisely one local branch is all
strong: its target is the observed four signs and its
rows are their private values. In c=1 no target satisfies
all four signs. A strong gate has the wide radius, a
weak gate the common smooth local shape with a fixed-length
core at the narrow radius.

For the exact word law, condition a uniformly translated
origin on all three fractional macro-cell coordinates. Then
every prescribed real-offset observation is either a
deterministic common value, or a function of a single
gate at a fixed macro-index shift. A detector indicator
has form A(P), a carrier indicator form A(P)+S B(P),
with B=(a/2)(1_{P=l}-1_{P=l+1}) of private mean zero.
At any point in the mutable part of a gate the phase label
is the gate indicator or its complement; common core and
exterior labels are constants. Macro shifts add known
private residues and multiply signs by known ±1, which
preserves this form. This includes words crossing seams,
gate boundaries or merging layers.

In expanding any product of requested labels, dependence on
c requires an odd number of D carriers. After averaging
the independent X,Y,Z, each corresponding single-role
carrier count must then be odd. Thus all four roles must
supply a carrier. If a role is present in only one factor
in the total product, its private mean-zero carrier
annihilates the term. A c-dependent product therefore needs
at least two factors per role, i.e. eight. The full
arbitrary-offset binary word laws agree at every order ≤7.
In particular one-gate marginals are equal; each gate
position/type has identical counts of strong and weak
profiles between samples.

## Straight tube architecture and full coordinate cuts

Choose wide radius R much smaller than every fixed transverse
row and band spacing, narrow r≪R, and guard width a_g≪r.
Each ordinary y-row/z-band pair carries its main tube. In
each y macro-cell add one guard-row coordinate and in each
z macro-cell one guard-band coordinate. Fill the Cartesian
pairs involving at least one guard coordinate with common
elliptic x-tubes, having semiaxis a_g at a guard coordinate
and the maximum current ordinary radius envelope at an
ordinary coordinate. The envelopes are periodic across the
axial macro-cells, have common maximum R in each wide
merge collar, and reach radius r at a short common seam.
The common flare can be chosen with bounded slopes and
integral ∫ dx/R_bar(x)^2 ≤ C_R/r over the cell. The weak
gate shapes are smooth, nested inside the envelope and
equal radius r over their cores. Main and guard tubular
supports are disjoint outside all merge collars.

At every axial macro boundary m_k create the common wide
high merge with one horizontal stripe around each z band
(independent of y), and one vertical stripe around each
y row (independent of z), as in the matched multirow
gate geometry. More explicit scalar definition: near any
tube use 1 minus the squared normalized transverse
ellipse coordinates, clipped to a common negative
plateau away from its support; their disjoint-support
maximum is the combined tube field. At m_k horizontal
scores are 1 minus squared normalized (x-m_k,z-z_j)
coordinates, choosing the appropriate ordinary or guard
z semiaxis; vertical scores use (x-m_k,y-y_i) in the same
way. Within each family the coordinate supports can be
chosen disjoint except where that field is inactive.
Take the maxima within the horizontal and vertical
families, then the same symmetric monotone smooth maximum
with the combined tube field. It equals an isolated
maximum and ignores separated inactive fields. All merge
support lies in the common area where tube radii are
axially constant and at their maximum. Thus smooth
regularity follows as in the earlier construction:
off the merge only one tube field is active at zero;
near merge active x derivatives have common sign, and
transverse derivative directions agree on coincident
row/band centers. The smooth maximum's nonnegative
gradient weights cannot cancel. Interpolating each gate
profile between the two choices preserves this regular
level construction, hence gives a periodic ambient
isotopy. For fixed parameters the smooth interfaces
have a common positive reach, not asserted uniform in M.

The true cut proof is by projection of straight loops,
not optimization restricted to flat cuts. If a slice
contains exactly the indexing coordinates of straight
phase loops, orthogonal projection of any Borel winding
cut contains that indexing set, and the slice itself
attains the lower area bound. For high x use any short
common seam of the axial macro-cells: all tubes have
their common minimum cross-sections there, which remain
inside all other axial sections. For high y choose a
slice avoiding all y rows and vertical stripe supports,
so its high section is exactly the union of horizontal
stripe sections repeated across the six axial merges.
Those stripes are independent of y. High z similarly
chooses a gap between z bands, realizing the straight
vertical stripe families. These high-cut areas are
identical and nonzero.

Low x uses the middle of any merge m_k. Each raw field
is maximal along x there because all tube radii attain
their per-coordinate maxima, and max merger layer
strength recurs at each m_k. Low y uses any y guard
center: at fixed x,z its guard tube score dominates all
ordinary y rows (the z semiaxis is maximal for its band).
It also maximizes the vertical stripe field, and the
horizontal field is independent of y. Thus all three
raw scores, and then the combined one, are maximal
there along y. Low z works by the symmetric cross-guard
argument. These maximal-high slices are exactly the
low straight-loop indexing sets, and their areas are
common because no gate changes any guarded slice.
Each such indexing set has nonzero area by choosing
coordinates away from the separated tube rows or the
merge collar where appropriate. This certifies all six
true areas and all coordinate woundings.

High is connected because all tubes open into the wide
merge grid (and pointwise accrue high at smoothing).
Inside a merge chart one may move x toward its center
without decreasing any score, then move toward a local
horizontal stripe center, or along an already high
vertical stripe to a horizontal stripe. The horizontal
and vertical stripes meet at their grid intersections
there, and consecutive axial merges connect by the
main and guard tubes even in the weak cases. Low
regions in each transverse z gap connect through their
(x,y) slices: at such z, high is just the separated
vertical merge ellipse array. Any low point in a z-band
can move z outward to its adjacent gap within that
band's monotone radial field without turning high.
All the gap slices join along a common straight z line
at x outside every merge collar and y off all tube rows.
Thus low is connected as well.

Every changed gate surface/volume patch belongs to a
translated copy of one common weak-versus-strong profile
of its gate type. The two masks have equal marginal counts
for each row/target/stage, hence exact oriented normal-area
and phase-volume equality. All differences are confined
to the finitely many fixed-length gate sections, each
maximum area O(R²), so |chi_A triangle chi_B|≤C R²
with C depending on the finite macro and branch grid.
Common-origin coupling gives D_8≤8 C R². Choose R
sufficiently small before r to meet epsilon. This
coupling does not certify exact 8th-order equality.

## Continuum variational separation

For c=0 fix a transverse macro-cell (i,j). In each axial
cell k select its all-strong row. Carry one flux unit
along that straight row through the cell, then at the
next common merge change to the next selected y row
inside the horizontal stripe of the same z band.
This joining is possible in one narrow x-monotone path:
within the middle of the merge collar keep z fixed and
interpolate y smoothly between the two rows, with
derivative zero near both ends. The whole interpolation
is inside the common wide horizontal stripe. Join to the
straight pieces inside their wide tubes by fixed-radius
supports and fixed-scale tapers. The connecting supports
can have radius bounded below by a positive constant
depending on R and merge dimensions, not on r, have
bounded slopes, and lie strictly in high. All transitions
are axially separated from the gates and seams and are
periodically repeatable (the last joins the first).
Equivalently there is a smooth periodic center path
(x,y(x),z_j) with radius profile strictly inside this
high set, comparable to R_bar in the straight pieces
or to a fixed positive radius at the joins.

For that path use the Piola field of a unit straight
axial current in a variable disk tube. Its mean x flux is
one, and its energy is at most C_R/r from the common
flare estimate and finite transfer cost in each merge.
It is solenoidal across the joins and tangent on the
tube wall (use the smooth axial parameterization and
the same uniform disk flux throughout). It is supported
entirely in the high phase, so the complementary
principle gives K_A,xx≥c_R r.

For c=1 every row in every axial macro-cell has at
least one weak core. Prescribe its entire local drop
1/6 in one such weak core and make every row's
voltage the same plateau k/6 at the adjacent
merge lift (one may relabel k so the rise lies between
the two respective plateau values). Use a common
affine-periodic background voltage with the same
plateaus, and add each row's periodic difference from
it through fixed disjoint transverse cutoffs equal
to one on the maximal main disk. These cutoffs leave
guards unchanged and are placed outside all main high
material. The resulting voltage has bounded gradient
depending only on R and the finite row/gate space, not
on r,a_g,eta. Its gradient is zero everywhere the merge
adds high, main tubes contribute only O_R(r²) at their
selected weak gates, guards O_R(a_g), and low phase
O_R(eta). Thus K_B,xx≤C_R(r²+a_g+eta). Taking a_g,
eta ≤r³ and r sufficiently small yields any desired
factor M using true continuous variational fields.
All exact word statements are independent of the
absolute tube sizes chosen to make that factor.
