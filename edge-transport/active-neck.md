# Active point measurements find an otherwise hidden bridge

Research draft, not peer reviewed. This is an exact point-label
oracle result for
[the equal-volume, equal-topology bridge pair](equal-topology.md).
It is not an instrument-noise bound or conductivity measurement.
The two candidate designs, their period L, the cubic laboratory
axes and the wider bridge radius fraction λ_A=L⁻ᑫ are known.
The global translation is arbitrary and unknown in the continuum
torus. The narrower fraction λ_B is at most λ_A/8 for all
sufficiently large L. Both have exact-minimum nominal carriers at
L=4m and central compensation cavities of the specified radii.

## Result

With exact noiseless point labels one can determine which
design is present with a deterministic adaptive algorithm
using
$$
       O(L^2+\log(1/\lambda_A))=O(L^2)
$$
queries and no prior knowledge of the translation. Fixed-success
adaptive worst-case query cost is also Ω(L²), so its order is
sharp in this model. In contrast any nonadaptive method of
fixed success bounded away from 1/2 needs
Ω(L²/λ_A²)=Ω(L^(2+2q)) point labels in the worst case.
This latter result is a lower bound, not an assertion of a
matching nonadaptive algorithm. It does not apply to an oracle
that directly reports patch geometry or covariance values.

The adaptive gain comes from finding one high cube, then
registering its faces to target a neighboring bridge
directly. It does not require reconstructing all interfaces,
estimating any macroscopic flow, or measuring down to the
much smaller scale λ_B. Position precision must still be
proportional to λ_A in units of the nominal voxel side.

## 1. Nonadaptive and adaptive lower bounds

Couple A and B by the same uniform translation. They have a
normalized disagreement volume
\(\nu=(3\pi/1024)L^{-2}(\lambda_A^2-\lambda_B^2)\).
For any q₀ fixed positions the probability of an unequal
answer in this coupling is at most q₀ν. This remains true
for random nonadaptive positions by coupling the seed too.
Thus under an equal prior on the two designs the best
success probability is at most (1+q₀ν)/2; the existence
of this one prior proves the stated worst-case lower
bound. The result concerns a fixed query budget.

For adaptive algorithms use the equal design prior and
the uniform translation in each design. Fix the algorithm's
random seed and examine its positions on the all-low
answer route. The first high answer, if any, occurs at
one of those positions. Since the high volume fraction
is N/L³ in both designs, the chance of a high answer in
q₀ steps is at most q₀N/L³ under either design.
The all-low route gives a single default choice. Hits can
improve on its prior success 1/2 only in the other
design, whose hit probability is bounded by q₀N/L³.
Averaging seeds proves adaptive success at most
(1+q₀N/L³)/2. With N=9L/4−2 this gives Ω(L²)
for fixed success. This is a lower bound before any
subvoxel registration enters.

## 2. Find a certified point in a nominal high cube

Take the two physical planes x=0 and x=1/2. Whatever the
lattice translation, one plane has its fractional x
coordinate in [1/4,3/4] within its voxel layer, with
endpoints included. Since the rank-three nominal
carrier winds in x by steps of at most one, it visits
every x layer. On each plane query a transverse grid
of pitch 1/8. For a sampled point P consider the eight
corners of the box P+[-d,d]³ with d=1/16.
Require P and all eight corners to read high.

Such a point exists on the good plane. In a high
cube of that layer choose a grid y location at fractional
coordinate in [1/4,3/8] and z in [1/4,3/4].
All box corners are internal to the same nominal high
cube and have y-distance at least 1/16 from its center,
so they miss the possible central cavity for large L.
P itself also misses it.

Conversely this test certifies P to lie in a nominal
high cube at distance at least d from its faces.
If the box strictly straddled a lattice face, choose
the farther box-corner coordinate from the grid
planes in each of the two transverse dimensions
(each of the two options is separated by 2d, so at
least one is at distance ≥d). The two selected
corners across the face now belong to two nominal
face-neighbour cubes. At least one is nominal low,
because in this minimum carrier all high cubes
have the same parity and there are no high faces.
Neither point is in a bridge, as an edge tube needs
two coordinates close to lattice planes and the
tube radius is much less than d. Thus they cannot
both test high. If the box is contained in one
nominal low cube, select a corner coordinate far
from the grid in all three dimensions; it is also
outside all bridges. Equality at the box boundary
does not prevent the certified margin for its center.
Low cavities cannot create a false positive.
The number of label probes is O(L²), including the
constant-size box tests.

## 3. Register the outer faces without mistaking a cavity

For each coordinate axis i take two parallel
axis-i rays starting at P shifted by ±d/2 in one
perpendicular coordinate. Query along the unit
segment from the start of each ray to its translate
by +e_i. Both rays stay at least d/2 away from
lattice faces in the transverse coordinates. Thus
there can be no added bridge material along them.
Their positive endpoint lies in the adjacent
nominal low cube, so reads low. At least one
entire ray misses the central cavity of the
original high cube: the two offsets are separated
by d, and the wider cavity radius is less than d/2
for large L. That ray has exactly the outer-face
transition from high to low.

For each ray starting high, bisect its high/low
endpoints, always preserving a high lower endpoint
and a low upper endpoint. A cavity on one ray
may give an earlier transition, but its high lower
endpoint can never pass the outer nominal face,
because all post-face points of the unit segment
are low. On the cavity-free ray bisection registers
the actual face. The larger of the available
high lower endpoints is therefore a one-sided
approximation to the actual face of the desired
precision. Repeat for x,y,z. Choosing the error
\(\xi=\kappa\lambda_A/256\) takes O(log(1/λ_A))
queries. Subtracting 1/2 in each registered axis
gives the center estimate of the same original
high cube, coordinatewise to precision ξ.

## 4. Target a bridge, not a hole

Every occupied cube in the exact-minimum carrier
participates in a physical 18-neighbour link.
Find a nominal high diagonal neighbour by testing
the approximate neighbouring centers at a fixed
extra offset (1/8,0,0). These points stay well
inside their nominal voxels and away from the
central ball and all edge tubes. Thus the test
reads the original cube color. At least one
diagonal neighbour is high. Its shared lattice
edge with the registered cube is alternating,
with two other incident nominal low quadrants.

Using the registered cube's coordinates, choose
the midpoint of that edge, shifted into one of
its nominal low quadrants by \(\rho=\kappa\lambda_A/8\)
in each of the two transverse coordinates.
The registration error is much smaller than ρ.
The axial location is within ξ of 1/2, so the
tube radius there differs little from κ/2 before
multiplying by the radius fraction. In the wide
design the query lies inside the positive high
bridge; in the thin design it is outside the
core, in the chosen nominal low quadrant.
There is no other tube or central cavity at this
point. The single label at that registered position
separates the designs. This proof uses a strict
margin on both sides of the two contact interfaces;
it does not read a label on a material boundary.

All parameters have been chosen as sufficient
absolute constants. The proof assumes no nearby
unrelated off-carrier high components in the starting
box: it uses the exact-minimum nominal pair, not
every possible excess-occupancy mask.

## Reproduction and practical scope

The [exact rational oracle checker](active_neck_check.py)
constructs the nominal paths, alternating cores,
and central cavity volume using rational
comparisons (no threshold computed by floating
point). It tests the two designs at several
translations, including an exactly aligned plane,
verifies the one-sided registration error, and
reads the two different targeted labels.
Use Python and the existing standard-library path
generator to reproduce the
[transcript](active-neck-check.txt):

~~~sh
set -o pipefail
python3 -B active_neck_check.py | cmp - active-neck-check.txt
~~~

The oracle abstracts exact labels at arbitrary
subvoxel positions. Its asymptotic separation of
adaptive and nonadaptive queries therefore does not
make claims about real imaging resolution, component
segmentation errors, arbitrary unknown defect families,
or practical acquisition time.
