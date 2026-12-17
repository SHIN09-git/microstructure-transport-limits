# Identical topology and phase volume, diverging conductivities

Research draft, not peer reviewed. This is a constructive
consequence of
[the three-parameter sparse crossover](rounded-crossover.md).
It keeps the actual high phase **bridged in both members**,
not just connected in their common voxel discretization.
It gives a growing conductivity **ratio**, not a nonzero
absolute difference at a fixed contrast.

## Statement

Fix p>2, q>0 and \(0<\gamma<\min\{p/2,p-2\}\).
There are binary periodic 3D continuum pairs A_L,B_L
for L→∞ along the multiples of four, with common
coefficients 1 and η=L⁻ᵖ, such that:

1. An ambient periodic homeomorphism, preserving the
   period winding classes, sends both phase sets of A_L
   to the corresponding phase sets of B_L. The high
   material is connected in each periodic cell and its
   lift winds in all three directions. One connected
   low component also winds in all three directions.
   This does not assert that every low cavity belongs
   to that component.
2. The phase fractions are **exactly** equal. The nominal
   voxel labels and the unweighted bridge-incidence
   graph are the same, including its winding vectors
   and any unweighted graph-cut cardinalities. An
   area-weighted physical minimal cut need not be the same.
3. For k point samples with any offsets and a common
   uniformly translated origin, the joint phase word
   distributions have total variation at most
   $$
      D_k\le \frac{3\pi}{1024}\,k L^{-2q-2}.                     \tag{1}
   $$
   In particular any fixed number of samples has
   vanishing disagreement.
4. Uniformly in every nonzero direction e,
   $$
       \frac{k_{A_L}(e)}{k_{B_L}(e)}
            \sim \frac{L^\gamma}{q\log L}\longrightarrow\infty.   \tag{2}
   $$
   Equivalently the normalized tensor ratio lies between
   1−o(1) and 1+o(1) in Loewner order after taking out the
   displayed scalar factor.

This does not claim identical finite k-point statistics,
fixed-contrast discontinuity, or indistinguishability
under a measurement that can resolve the two bridge radii.

## 1. Balanced geometry

Use any exact rank-three minimum at L=4m, with
N=9m−2 high cubes and M=9m alternating unit edges.
The [rigidity result](rigid-carrier.md) gives their
stationary path graph and the same orientation Q_s.
On every alternating edge put a positive high core
with radius fraction
$$
 \lambda_A=L^{-q},\qquad \lambda_B=\exp(-L^\gamma).
$$
The tube radius is R(t)=κ min(t,1−t), κ=1/8.
Both edits are the bridge type. The new volume of high
material per edge is exactly \(\pi\kappa^2\lambda^2/24\):
the core disk occupies area πλ²R² and exactly half of
it was nominally low. Its axial integral uses
∫_0^1 min(t,1−t)²dt=1/12. No two tapered tubes overlap
except at their null boundaries.

Inside every original high cube remove a central low
ball of the corresponding radius r_λ satisfying
$$
      r_\lambda^3=\frac{\kappa^2 M\lambda^2}{32N}.
$$
Indeed N such balls remove exactly πκ² Mλ²/24 volume.
For all sufficiently large L the balls lie inside the
allowed radius 1/16 in the crossover theorem. They
are disjoint from all outer contact tubes, and do not
change the connectivity through the original high cube.
The volumes of both high phases are therefore exactly
N, i.e. phase fractions N/L³. Both have the same number
and placement of cavity centers, but the cavity radii
are different.

## 2. Actual phase topology is the same

In each edge tube preserve the axial and angular
coordinates and transform the normalized radius
x=r/R(t) by the increasing piecewise affine map
sending (0,λ_A,1) to (0,λ_B,1). Its inverse interchanges
the two radii. It is the identity at the outer tube
walls. The map extends continuously at the axis and
at either tapered endpoint: the support diameter in
the normal direction tends to zero there. For each
central cavity use the corresponding radial map from
r_A to r_B, preserving the boundary of a fixed larger
ball wholly inside the cube. These bijections have
disjoint supports (except null boundaries on which
they agree) and the identity elsewhere. They give a
periodic homeomorphism with periodic inverse; the radial
maps can also be continuously interpolated to identity.
Its lift commutes with the three period translations.
It matches the two actual phase partitions, for example
using the open phase interiors and their interfaces.
This is a topology statement, not a volume-preserving
transport of each local neighbourhood.

The open high material remains connected inside each
punctured cube. At a non-endpoint of a bridged edge,
each of the two nominal high sectors joins the positive
high disk in a neighbourhood of that sector. Thus
every physical link of the original high graph joins
the corresponding high components in the actual
geometry, and the overall high phase is connected
and inherits all three windings. Changing the positive
core radius does not change that graph.

For the low windings, all high material lies inside
a buffer of at most N+2M=O(L) unit cubes: the original
high voxels and the two additional incident nominal low
cubes per bridged edge. For each coordinate axis, project
those buffer cube indices onto its transverse lattice
plane. A transverse index pair not in that projection
gives a low axial line through voxel centers. There is
one lattice triple for which all three pair projections
are absent: the union of forbidden triples has size
at most 3(N+2M)L, which is less than L³ for large L.
The three resulting low lines cross at a common low
voxel center and each represents a physical winding.
The interior holes may be distinct low components,
but the two patterns have the same topology by the
homeomorphism, including their spanning component.

## 3. Statistical distance and effective tensor ratio

For sufficiently large L, λ_A>λ_B. The added high
parts in the nominal low sectors are nested, as are
the removed central balls in the nominal high cubes.
These changes are in disjoint regions. The normalized
symmetric difference is therefore exactly
$$
  \frac{2(\pi\kappa^2 M/24)(\lambda_A^2-\lambda_B^2)}{L^3}
       =\frac{3\pi}{1024 L^2}(\lambda_A^2-\lambda_B^2).
$$
Couple the joint phase words by the same translated
origin: any disagreement requires at least one offset
in the symmetric difference. The union bound gives
(1) for arbitrary real offsets, including mixed phase
words, without assumptions about independence.
The phase-volume equality is exact by the balancing
calculation, not by this bound.

Here \(T_A=q\log L\) and \(T_B=L^\gamma\), so
√η T_j→0 for both. The short-log bridge weights
satisfy \(w_j\sim\pi/(4T_j)\).
Since γ<p−2, the ambient contribution ηI is
lower order in both materials, relative to w_j/L².
The three-parameter crossover with the allowed
central cavities therefore gives
$$
       \mathcal K_j=(1+o(1))\,\frac{\pi}{4T_j L^2}\,Q_s
       \quad\text{as relative quadratic forms}.
$$
The common Q_s is positive definite, so their ratio is
(2), uniformly over directions. The individual
conductivities go to zero; the useful conclusion is
their unbounded ratio along the specified contrasts.

### Radius tolerance within this construction

Independently replacing each positive bridge radius by
any factor in a fixed compact interval of positive
multipliers leaves the conclusion unchanged. Then
T_j changes by a bounded amount. In each material
choose the cavity volumes to remove its own actual
total gain (replacing Mλ² by the sum of individual
radius fractions squared); the graph and homeomorphism
argument still hold with radius maps defined per tube.
For large L the two bridge widths remain ordered across
the families, and (1) continues with a constant
factor determined by the chosen multiplier bound.
This tolerance is restricted to radius deformations
of the stated pattern, not accidental loss of a bridge
or arbitrary changes to the cell.

## Related work and reproducibility

[Network approximation for high-contrast composites](https://doi.org/10.1137/S0036139996301891)
and [transport in triply periodic bicontinuous media](https://www.sciencedirect.com/science/article/pii/S1359645424004932)
are relevant precedents for geometry-sensitive transport.
The present pair compares positive bridge designs within
one phase topology and uses a sharp asymptotic high-contrast
law and exact local-volume compensation. No priority claim,
physical fabrication claim or finite guaranteed ratio at
a specified contrast is made here.

The [checker](equal_topology_check.py) verifies exact
radial maps, volume compensation, and the projected
buffer calculation for representative integer periods.
It also gives a diagnostic scalar impedance ratio
(not a continuum solver).
The [checked transcript](equal-topology-check.txt) is
reproduced with Python and mpmath:

~~~sh
set -o pipefail
python3 -B equal_topology_check.py | cmp - equal-topology-check.txt
~~~
