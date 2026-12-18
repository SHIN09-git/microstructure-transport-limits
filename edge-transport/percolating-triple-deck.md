# Exact three-point matched 3D media with all winding cuts and a fixed contrast gap

Research draft. There are two smooth periodic 3D media with identical
phase fractions, exact full three-point word laws at all real offsets,
all six true continuum minimum winding-cut areas, identical full oriented
interface normal-area measure, and periodic ambient isotopy. In each
sample both phases are connected and wind in all three coordinates.
There is a common positive reach floor (small but independent of
the final protrusion scale h). Nevertheless the tangential
conductivities differ at one common fixed nonzero weak contrast.
The separation is small, bounded below by c delta^4 (t h)^4
for the shapes below, with t proportional to h² and fixed
delta>0 sufficiently small. This is not a tenfold gap, matching
fourth or higher laws, or evidence about manufacturing tolerances.

The ingredients are the previously established cyclic three-deck
transport obstruction and its strict four-chain margin, now made
compatible with simultaneous winding by a periodic background. All
label matching is exact on the smooth geometry, not on a digitization.

## Common winding background and local deformations

Use unit coordinates (s,y,z), slab high |s|<p/2 with p fixed
away from zero and one; write s_0=p/2 for its top interface.
In each of the 24 y-period cells add one narrow straight high
conduit along s through the low slab, centered at (i/24,z_H),
and one narrow straight low conduit along s through the high slab,
centered at ((i+1/2)/24,z_L). Choose z_H,z_L distinct and separated
from each other, and all lateral shaft radii at most a very small
common constant b (in particular much smaller than 1/24). These shafts
continue the appropriate phase across the periodic s seams.
Smooth each conduit-to-slab junction monotonically in the
transverse radius, so in its chart the radius of the added
phase disk is constant in the opposite phase interior, increases
toward its original slab and joins its two flat faces. This
can be made explicit: for a high shaft use a regular level
a_H(s)-xi(r_perp)≤1, where a_H≤1 on the high slab,
crosses 1 with nonzero derivative at either face,
is monotone toward a plateau >1 into each adjacent low
side, and xi is a smooth decreasing radial function, zero
outside radius b, with nonzero derivative at the positive
levels needed to join to the fixed-radius shaft.
For low shafts apply this same specification to the complementary
phase. The shaft charts are disjoint, and outside them both
local rules give back the same flat slabs. These smoothly
joined shafts yield connected high and low phases: the
corresponding original slab fibers minus the other disjoint
conduit disks are connected, and their own straight additions
attach across the other slab. Call the fixed common background
X_0. It is invariant under y↦y+1/24.

Take the cyclic sets
A={2,4,12,13,15,17,18,19,20,21,22,23} and
B={1,6,12,14,15,16,17,19,20,21,22,23}.
Their exact three-deck is the known checker-certified one,
with an explicit fourth-deck difference. In sample X_S
apply the diffeomorphism

    (s,y,z) ↦ (s+u_S(y) zeta((s-s_0)/h), y,z),
    u_S(y)= t Σ_{i∈S} psi((y-i/24)/h),

where psi is a nonnegative smooth bump with maximum at zero
and compact support in an h-neighborhood of each high shaft
center, zeta is a nonnegative smooth compact cutoff equal to
one near zero, and t=gamma h². Thus each support avoids all
low shafts and the bottom slab interface. On these y supports the
background high phase near s=s_0 is decreasing along s
(high below the relevant upper boundary, or all high in a
core). The sign stays so throughout the cutoff collar owing
to the monotone high shaft junction. The map shifts in s
in the positive direction without changing membership outside
that collar. Consequently each local modification is a
positive phase addition P_i, disjoint from the other y
patches, and P_i is an exact y-translate of P_0 by i/24.
The full indicator has the form chi_0+Σ_{i∈S}1_{P_i}.
The maps are smooth, uniformly C² bounded and arbitrarily
C¹ close to identity as h tends to zero. The original fixed
background has positive reach; the uniform normal-chord
argument on its fixed charts and the bi-Lipschitz map preserve
a smaller common reach floor (take gamma small if needed).
They are isotopies supported in the top collar. Connectedness
and winding are preserved.

## Exact cuts and exact order-three matching

Use the straight-loop projection lower bound and a planar
slice attaining it. In direction s, choose the slice for
the high cut in the deep low slab outside the deformed
collar. High in that slice consists exactly of the fixed
high shaft disks, and each of their transverse locations
is high along the entire s-loop. Choose the low cut
similarly in the deep high slab through fixed low disks.
Their areas are exactly common.

For a y-cut in the high phase, take the y coordinate of a low
shaft center. It attains the minimum high column for each
fixed (s,z): the low shafts' cross-sections are maximized at
that y, the high shafts are absent there, and the protrusion
deformation vanishes there. Thus every high point in the slice
indexes a straight high y-loop. For a y-cut in the low phase,
take the y coordinate of a high shaft center with a present
bump. This simultaneously maximizes the base high column
and the top-collar bump, and the low shafts are absent there.
Indeed in the only region in which the shift acts the base
high indicator is decreasing with s on bump supports, and
its inverse s-coordinate decreases as the nonnegative bump
height increases. The chosen y slice therefore maximizes
the high column pointwise; the low points there index
straight low y-loops. Counts of these slices coincide between
the specimens because the chosen slice lies in a present
bump cell of identical shape.

For z-cuts use z=z_L for the high phase and z=z_H for the
low phase. At z_L the base high column is minimal
(maximal low carve, absent high shafts); at z_H it is
maximal (maximal high shaft, absent low carve), by transverse
radial monotonicity and disjoint shaft charts. The vertical
deformation is independent of z at fixed y, hence preserves
both pointwise extremal-column relations. Each slice
attains the projection bound from its straight loops, and
their areas are the same for the samples: the background
is exactly periodic in y by cells, the number of perturbed
cells is equal, and the column perturbation within each
is the same. This proves the six true areas for all Borel
loop cuts, not digital or planar-only minimization. Nonempty
straight-loop indexing sets in every phase and coordinate
also verify winding directly.

Volume and oriented normal-area measures coincide by the
same cell-translation of disjoint local amendments and
the equal number of amended cells. For any phase product
at up to three probes with arbitrary offsets, expand the
indicator decomposition. Terms involving k distinct
protrusions depend solely on the k cyclic relative offsets
of their centers: global y translation by a multiple of
1/24 preserves the complete background. The identical
cyclic decks for k≤3 give identical all-offset product
moments, hence identical full word laws. The same
translation argument cancels all paths involving at most
three distinct protrusions in the conductance proof.

## Continuity of the four-chain certificate from an extrusion

Let P_i^flat be the corresponding protrusion over a perfectly
flat slab with no shafts, extruded over all z, of mass
mu=t h ∫psi. Outside a z-band of width O(b) around z_H
the actual protrusion equals P_i^flat. Inside it the change
has s-length at most C t at each y,z (the graph moves
monotonically by at most t), with y-support O(h). Hence
|P_i△P_i^flat|≤C b mu with C fixed as b tends to zero,
using only the support width and the maximum vertical shift.
Both lie within O(h) of s=s_0 and y=i/24. Distinct-center
projection kernel entries for the homogeneous unit cube
are smooth, uniformly bounded on the resulting products
of patches even when the third coordinate is arbitrary,
because every distinct y separation is at least 1/24.
Replacing one patch measure at a time in an ordered
four-center integrated chain therefore changes its
normalized value (divide by mu^4) by at most C b.
The number of chains is fixed.

For flat extruded patches integration in z removes all
nonzero z Fourier modes in the three kernels: integrate
the first endpoint z, then the subsequent endpoints of
the remaining chain. The integrated projector has only
the two-dimensional (s,y) block, and at equal s and
distinct y preserves the e_y axis by reflection. Thus as
h→0 the flat normalized chain is exactly the signed 2D
chain certified in the three-deck obstruction, whose
difference is bounded away from zero even after the
finite-torus kernel corrections. First choose b so small
that the C b term is less than a quarter of that strict
margin, then h small. The actual 3D homogeneous distinct
four-center contribution therefore has the same
nonvanishing separation of order mu^4. This use of b
does not send shaft reach to zero with h: b is small and
fixed once and for all.

## Weak fixed-contrast transport separation

Set the two constituent conductivities to 1+delta and 1,
and load along y. Because X_0 now varies in y, its baseline
cell field g_delta is not exactly e_y, but
||g_delta-e_y||_L² ≤ C delta by the variational equation
against its corrector. Uniform piecewise gradient estimates
at the fixed background interface and interpolation give
g_delta→e_y uniformly on either phase in each patch
neighborhood as delta→0. Its fields are translation
equivariant by 1/24. This is the only change to the
local-resolvent formula for the flat baseline:
on the union of additions the exact conductivity increment
is

    delta <g_delta|_P,(I+delta T_delta)^(-1) g_delta|_P>,

where T_delta is the restricted baseline gradient resolvent.
This follows by completing the full quadratic for a
coefficient addition delta·1_P; in particular the first
positive term is not omitted for a nonconstant field.
The diagonal block resolvents are translates, and the first
three off-diagonal path orders involve at most three centers
and cancel between prefixes S=A,B, as do repeated-index
paths of the next order. On each fixed separated patch
neighborhood, the contrast-uniform local piecewise gradient
estimate and its adjoint give O(mu) norms of off-diagonal
T_delta blocks and o_{delta→0}(mu) difference from the
homogeneous blocks uniformly in h, exactly by nested
localization and interpolation as in the three-deck
transport proof. The background is fixed and smoothly
transmitting (though its shaft constants can depend on b),
so the same local elliptic estimates apply. Even though
P lies on the low side of the background, the estimates
are one-sided and uniform up to the fixed interface.
The endpoint fields differ from e_y by o(1) uniformly,
and the diagonal resolvents differ from identity by O(delta).
Consequently the degree-three off-diagonal contribution,
after normalization by delta^4 mu^4, tends to the certified
homogeneous four-center value as delta→0, uniformly for
small h. All higher block powers are O(delta^5 mu^5);
there are finitely many blocks and ||g_delta|_P||²=O(mu).
Choose one fixed nonzero delta small enough, then h small
enough. The strict separation follows. No use is made of
a lower bound derived from an unverified change of topology
or a finite-contrast numerical fit.
