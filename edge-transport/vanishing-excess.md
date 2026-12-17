# Positive transport prediction with vanishing fractional surplus

Research draft, not peer reviewed. This extends
[bounded-excess carrier rigidity](rigid-carrier.md) to
any surplus o(L). The high phase is still a binary cubic
voxel mask with true face and edge contacts, and its
18-neighbour winding rank is exactly three. The tolerance is
a surplus in the **total count of high voxels above the
sharp three-winding minimum**. It is not an arbitrary
fixed-volume voxel error, a manufacturing tolerance on
contact geometry, or statistical identifiability.

## Main result

Let n_*(L) be the exact
[rank-three occupation minimum](sparse-carriers.md), write
K=n−n_*(L) for the surplus, and put J=K+1. For all cells
with J/L sufficiently small, the high-face graph has no
winding. For some s∈{−1,1}³ let
Q_s=(4/5)I+(2/5)ssᵀ. Then the reduced edge tensor G satisfies
$$
   L^2 G = Q_s+O(J/L).                                          \tag{1}
$$
The continuum tensor for phase conductivities 1 and η satisfies
$$
 \mathcal K_{L,\eta}=\eta I+\frac{\sqrt\eta}{L^2}Q_s+
     O\!\left(\frac{\eta}{\log(L/J)}
                       +\frac{\sqrt\eta\, J}{L^3}\right).         \tag{2}
$$
The operator-norm constants are absolute, and (2) holds
uniformly for η∈(0,1] once L/J is sufficiently large.
Thus for K=o(L) the leading axial coefficients and
eigenvalues, including the critical crossover
ηL⁴→finite positive constant, are unchanged by this
amount of arbitrary excess occupancy.

The proof cannot be obtained by allowing the fixed
constant in the bounded-excess theorem to grow with K.
One needs a voltage trial whose spatial Lipschitz constant
on the long carrier is absolute even as the surplus
diverges. The construction below flattens only O(J)
units of progress along the principal routes, imposing
every high-face constraint and shorting the attached
extra clusters when needed.

## 1. Core geometry and only O(J) unwanted links

The rank-three core extraction and length estimates of
the [rigidity proof](rigid-carrier.md) are quantitative:
the retained core is the same K₄ winding orbit, since
its length is at most (9/4)L+O(J)<(5/2)L. Its path lengths
are Lℓ_ab/4+O(J), with ℓ=(1,2,2,1,1,2), each path has
at most O(J) exceptional steps, and each lies within O(J)
of its scaled canonical envelope. This uses that the
sum of the four triangle lengths is twice the core
length; the three axial triangles lose only O(J) units
of axial progress and the remaining one only O(J) units
of its two-coordinate progress. The retained carrier is
connected and has at least n_*(L) sites. At most K high
sites are outside it.

Orient each path by its distinguished coordinate, with
sign chosen for positive progress. Except for O(J)
exceptional steps it progresses by one; all other
increments lie in {−1,0,1}. A path of t steps therefore
visits at least t+1−O(J) distinct integer progress levels.
The number of sites in a **repeated** level is at most
twice the number of visits in excess of one per level,
so is O(J). An extra neighbour link internal to the route
must hit one of those sites. Indeed the progress values
of two neighbours are equal or differ by one; a periodic
offset in this coordinate is impossible since the path's
entire span is at most L/2+O(J). Equal progress gives
a repeated level. Two unique consecutive integer levels
must be reached consecutively along the path, since
any intervening walk with step change ≤1 would revisit
one of the two levels. Such a link was already prescribed.
This proves an O(J) bound on extra links inside each
route, not an O(J²) bound from counting large windows.

Between different routes, the positive separation of
nonincident canonical envelopes and the angle bound
at incident ones force any extra link into an O(J)
neighbourhood of a common branch vertex. There are only
O(J) route sites there, since their progress is within
O(J) of an endpoint and only O(J) visits are repeated.
All extra sites altogether create at most O(K) links by
the lattice degree bound. Thus only O(J) extra physical
18-neighbour links exist. Every high-face link is either
an extra link or an exceptional path step. A face winding
requires at least L steps on one simple circuit, so
does not occur for small enough J/L. Each face component
has at most O(J) sites.

## 2. Flatten intervals rather than pay high-phase energy

Use the normalized four branch voltages u_a minimizing
the ideal K₄ network for direction e, as computed in
[the joint crossover](joint-crossover.md). Rotate the
coordinates to the canonical winding orbit. The
physical affine voltage jump assigned to route ab is
L(u_b−u_a+e·W_ab), of size O(L|e|). Express each route
voltage as a function of its signed progress coordinate
between the two branch endpoints. Its net progress is
the path length plus O(J). Flatten this function on the
following closed intervals:

1. An O(J) interval from each branch endpoint (with a
   sufficiently large constant). Include the possible
   O(J) overshoots of progress beyond the endpoints
   in the constant values there. These plateaux impose
   common voltages on all cross-route neighbours near
   a branch, in their common physical lift.
2. For every same-route high-face link that changes the
   progress by one, include the unit interval between
   its endpoints. The O(J) link count bounds the total
   length. Face links at equal progress are already tied.
3. Group the at most K off-carrier high sites into
   clusters by a fixed bounded-range lattice graph, for
   example all links with torus distance at most three.
   Take physical lifts of each such cluster; all its
   cycles have zero winding for small J/L, because
   its step lengths are bounded and size is at most K.
   A cluster of size q has diameter O(q). If it
   attaches through any 18-contact to only one carrier
   route, include the interval between the smallest
   and largest progress values among its attachments.
   Its length is O(q). In this comparison lifts along
   that route cannot differ by an extra period: the
   lifted path has coordinate widths at most L/2+O(J)
   and all attachments to the lifted cluster are at
   distance O(q)=o(L). If a cluster attaches to
   distinct routes, those routes must meet at a common
   branch, by envelope separation. All attachments
   are within O(J) of that same branch and use its
   already-flattened voltage in the consistent lift.
   A cluster with no attachments needs no interval.

The total blocked progress on any route is O(J).
On its complement take a constant slope with the correct
full endpoint voltage difference. Hold that voltage fixed
on each blocked interval and in any overshoot; assign
to each off-carrier attached cluster its common
attachment voltage. Give any unattached cluster a
constant reference voltage, with its lift translations
using the prescribed affine jumps. All these assignments
are consistent at every high face; in fact they make
every extra cluster-to-route link equipotential.
The slope along a route is O(|e|), and the sum of
squared differences on it is at most its number of steps
times the squared slope, since progress changes by
at most one in each step. This differs from its ideal
series energy by at most O(J|e|²). Off-route edges
among carrier sites have voltage differences O(|e|)
and are O(J) in number. All cluster links (including
within clusters) contribute zero. The resulting total
alternating-edge energy is at most
L eᵀQ_s e + O(J|e|²). Conversely the retained path
graph is a lower bound on the reduced energy:
original high-face links give zero on compatible data,
and any nonalternating diagonal joins the same values
via two high faces. The prescribed path minimum with
the path lengths of §1 is
L eᵀQ_s e + O(J|e|²). Dividing by L³ proves (1).

### Uniform Lipschitz control on the carrier, not on isolated clusters

On the paths the new assignment differs from the
scaled ideal envelope potential by O(J|e|), using
the O(J) blocked progress and the O(J) geometric and
length deviations. The corresponding periodic correction
on the ideal envelope union is uniformly Lipschitz,
as in the rigidity proof. For carrier points separated
by physical torus distance at least J the additive
O(J|e|) error yields the same Lipschitz bound up to an
absolute factor. Two closer sites on the same route are
controlled exactly by its distinguished coordinate
and bounded slope; the consistent path lift can be
used since the route widths are below L/2+O(J).
Closer sites on different routes lie in the selected
plateaux of one common branch; their full voltages
are equal in that physical chart. Thus the periodic
correction is uniformly Lipschitz on the whole
retained carrier, despite K being unbounded. Do not
assert this bound for neighbouring off-carrier
clusters of disparate sizes; the next step treats their
additional low-phase cost separately.

## 3. Uniform continuum lower estimate

Let E_loc be the energy on the alternating contact
tubes and on the disjoint high retained cube portions
used in the [sharp lower transfer](README.md).
In the face forest each high component now has O(J)
vertices. A sum of face trace errors along a path
then costs at most O(J) times that component's
retained energy per site. Summing over sites yields
a bound C J² rather than an absolute constant in
the squared transfer estimate on alternating tubes.
The same completion of squares gives
$$
  E_{\rm loc}\ge
     \frac{\sqrt\eta}{\sqrt{1+\eta/3}+C\sqrt\eta\,J^2}
                  L^3G(e).                                     \tag{3}
$$
It is not necessary that √η J² be small. Losing the
factor in (3) costs at most O(η LJ² |e|²), since the
unreduced order of this term is √η L and
1−(1+x)⁻¹ ≤ x. After normalization the loss is at
most O(η(J/L)²|e|²), negligible compared to the
ambient term when J=o(L), uniformly over η.

Apply the periodic residual identity of the
[joint crossover lower bound](joint-crossover.md) to
add the ambient energy η L³|e|² without double
counting. The local regions have total volume O(L);
restrict the positive residual to them and use
the loss δ=1/L on the low gradients, exactly as there.
This loses O(η L² |e|²) unnormalized. Substitution
of (1) into (3), and division by L³, gives the lower
half of (2).

## 4. Uniform continuum upper estimate

Extend the **carrier** periodic correction to a periodic
Ψ on the whole torus with Lipschitz constant O(|e|)
and size O(L|e|). For an unattached cluster choose
its constant physical voltage from e·x+Ψ(x) at any
one of its sites. For an attached cluster the chosen
voltage was a carrier attachment's voltage. In either
case its difference from e·x+Ψ(x) at sites of that
cluster is O(q|e|), by the cluster diameter O(q).

Let Γ be the polygonal union of the six actual routes
and spanning trees of the extra clusters in their
bounded-range graph. It has total length O(L) and
at most O(J) connected components. A tree or route
can be traversed with length at most twice its own
length, so its r-neighbourhood is covered by
O(length/r+1) balls of radius 2r. Summing gives
volume O(Lr²+Jr³), not an estimate involving the
number of short pieces. Use the same logarithmic
cutoff around Γ as in the crossover proof. Keep it
one up to a sufficiently large fixed radius and
zero beyond R=√(L/J); use the logarithmic profile
between. This radius tends to infinity when J=o(L).
With V=e·x+χΨ, dyadic shells now give
$$
 \int_{r_0<d(x,\Gamma)<R} d(x,\Gamma)^{-2}
       \le C(L\log R+J R).
$$
The cutoff budget is therefore
$$
 \int|\nabla(\chi\Psi)|^2
 \le C |e|^2\left(
          L R^2+J R^3+
          \frac{L^2(L\log R+J R)}{(\log R)^2}
          \right)
 \le C'|e|^2 L^3/\log(L/J)
$$
for L/J sufficiently large. Periodicity cancels
the mixed ambient integral as before.

At low cube indices sample V; use the graph trial's
voltage on high cubes. All these inputs near the
carrier and away from extra clusters differ over a
vertex star by O(|e|). Near a cluster of size q the
inputs differ by O(q|e|), and there are only O(q)
incident vertex stars. The star extension then
contributes low exterior energy at most
Cη |e|²[L+Σ q³], apart from the ambient V bound.
The fixed-width blending near Γ is in low material
outside all contact tubes, and the same sum bounds
its discrepancy cost. Indeed the local blended
values lie in the range of star inputs and the
background there is uniformly Lipschitz because
χ=1 on a sufficiently large fixed-width neighbourhood.
Since Σ q³≤K³ this extra cost divided by L³ is at
most Cη(K/L)³|e|². The high parts of the star
construction are constant outside the tubes, as
all face constraints are satisfied. The explicit
contact trials then have the sharp leading cost
√η times the graph trial energy, with relative
O(√η) axial/annular correction; after normalization
its extra is O(η/L²). Together these estimates
give the upper half of (2). Their constants do not
depend on the particular clusters or on K.

## An example of why the surplus scale matters

If an entire isolated axial high face line is added
to a sparse carrier, it takes at most L extra sites.
The x-directed conductivity is then at least 1/L²
by integrating the squared affine voltage drop along
the high line's unit cross-section. With η=L⁻⁴ this
is much larger than the order L⁻⁴ in (2). Thus one
cannot extend the stated positive prediction to
arbitrary O(L) extra occupancy. Neither the test
nor (2) concerns subvoxel changes to a contact.

The [exact finite control](vanishing_excess_check.py)
constructs growing attached and unattached clusters,
applies the progress plateaux, checks all face
voltages in physical lifts and independently
solves the resulting reduced graph. Nine periods
from 64 to 1024 are checked. The fixed output is
[here](vanishing-excess-check.txt). The displayed
decimal column summarizes a rational result; all
the graph comparisons in the checker are exact.

~~~sh
set -o pipefail
python3 -B vanishing_excess_check.py | cmp - vanishing-excess-check.txt
~~~

The convergence claim is analytic. The checker neither
samples random media nor proves a continuum simulation
converged.
