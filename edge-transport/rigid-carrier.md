# Rigidity of nearly smallest conducting voxel carriers

Research draft, not peer reviewed. Binary periodic cubic voxels,
high coefficient 1 and low coefficient η. The winding rank here
uses the full physical 18-neighbour high graph, not just a
connectivity flag or a fitted predictor. The result concerns a
near-minimum high-site budget. It does not hold for arbitrary
phase fractions or for contacts altered at subvoxel scale.

## 1. Predicting the tensor from a sparse certificate

Let
$$
 n_*(L)=\left\lceil\frac{9L}{4}\right\rceil-2+
                     \mathbf 1_{\{L\equiv3\bmod4\}}
$$
be the [exact minimum](sparse-carriers.md) occupied high volume in
voxels for rank-three 18-neighbour winding. Fix an integer K≥0.
For **any** such rank-three mask with n≤n_*(L)+K, once L is
large enough depending on K, its high faces do not wind. There
is a body-diagonal sign vector s∈{−1,1}³, up to overall sign,
such that its continuum effective tensor is
$$
 \mathcal K_{L,\eta}=\eta I+\frac{\sqrt\eta}{L^2}\,
      Q_s+O_K\!\left(\frac{\eta}{\log L}
                       +\frac{\sqrt\eta}{L^3}\right),\qquad
 Q_s=\frac45 I+\frac25 ss^\top .                                 \tag{1}
$$
The error is in operator norm, uniform over masks in this class
and over η∈(0,1]. Its sharp reduced contact tensor satisfies
L²G=Q_s+O_K(1/L). The body diagonal may vary with the mask.

For an exact minimum at L=4m≥4, the reduced contact tensor is
**exactly** G=Q_s/L². With one orientation and the branch
sites fixed there are \(\binom{2m}{m}^3\) distinct exact
minimizers obtained by interleaving steps, all with that same
tensor. For example this gives more than 2^1521 distinct
anchored masks at L=1024. All three coordinate-axis
coefficients of L²G are 6/5 independent of orientation.
The two smaller eigenvalues of Q_s are 4/5 and the largest
is 2. Thus in this promise class, the high-site budget and
rank alone determine the leading axial coefficients and
eigenvalues; one diagonal label fixes the leading full tensor.
This is a model-based spatial prediction, not an inverse
formula from aggregate statistics.

## 2. Short-core topology forces almost every step

Choose a spanning forest and three independent fundamental
windings as in the sparse budget proof. Remove leaves and
suppress degree-two vertices. For large L the retained
rank-three carrier is connected, since a disconnected
one would require at least (5/2)L steps. It uses v≤n
sites and q=v+2 steps. Thus q≤(9/4)L+O_K(1), which is
less than (5/2)L. The same short-core classification forces
K₄ with the same three chord windings
$$
    W_{12}=(1,0,0),\quad W_{13}=(0,-1,0),\quad
    W_{23}=(-1,-1,-1)
$$
after a cube symmetry and a relabelling. The four triangles
012, 013, 123, 023 then wind respectively as +x, −y, −z,
and (−1,−1,−1). Each step of the core is counted twice
in the four triangles. Hence the three axial triangles
have lengths L+O_K(1), and the last triangle has length
(3/2)L+O_K(1).

In an axial triangle, all but O_K(1) steps use the
correct signed axial coordinate, because any step that
does not use it loses at least one from its unit axial
progress bound. In the last triangle all but O_K(1)
steps use two negative coordinate components, because
the total projection in the (−1,−1,−1) direction is 3L
and the maximum progress per step is two. Matching these
constraints on the shared paths gives the table below,
with at most O_K(1) exceptional steps on each path.
Here a path orientation is always the smaller-to-larger
branch label.

| Path | Nonexceptional signed steps |
|:---|:---|
| 01 | (1,−1,0) |
| 02 | (−1,−1,0) or (−1,0,−1) |
| 03 | (1,1,0) or (0,1,1) |
| 12 | (1,0,−1) |
| 13 | (0,−1,1) |
| 23 | (−1,0,−1) or (0,−1,−1) |

Write a,b,c,d,e,f for the six path lengths, in that order
only within this paragraph. Set the lifted branch p₀=0
and lift the star paths from it. Using the short paths 01,
12, 13 and the prescribed chord windings gives, up to
coordinate error O_K(1),
$$
\begin{split}
 p_1&=(a,-a,0),\\
 p_2&=(a+d-L,-a,-d),\\
 p_3&=(a,L-a-e,e).
\end{split}
$$
The distinguished coordinate of the other paths then yields
b=L−a−d+O_K(1), c=L−a−e+O_K(1), f=L−d−e+O_K(1).
Each of those three displacement vectors has L¹ norm
L+O_K(1), so individually b,c,f≥L/2−O_K(1). Their sum
is the length of triangle 023, namely 3L/2+O_K(1).
It follows that b,c,f=L/2+O_K(1), and solving the three
linear relations gives a,d,e=L/4+O_K(1).
For the longer paths the two allowed step counts each
equal L/4+O_K(1), as seen from their two nondistinguished
coordinates. The at most K other occupied sites need not
lie on those paths, since the retained carrier has at
least n_*(L) sites.

At L=4m with an exact minimum all the triangle lower bounds
are exact. There are no exceptional steps, the
long-path lengths are 2m and the short-path lengths m.
The branch positions are exactly
$$
 (0,0,0),\quad (m,-m,0),\quad (-2m,-m,-m),\quad(m,2m,m).
$$
Each long path uses exactly m copies of each of its indicated
steps, which can be put in any order. The lower bound
guarantees that all such interleavings give the required
site count: a repeated non-branch site would produce the
same rank-three windings on fewer sites. Conversely the
classification above shows that every minimum in these
periods comes from such interleavings, up to translation,
vertex relabelling and cube symmetry.

## 3. Uniform separation of the six route envelopes

Divide the exact L=4m lift by m, putting the coarse period
at four. The three short paths are confined to their
straight segments. For each long path let U and V be its
two allowed directions; its possible positions are
the parallelogram p+aU+bV, 0≤a,b≤1, with the indicated
branch start p divided by m. These six convex sets in
the coarse torus intersect one another only at prescribed
common branch vertices, including their correct periodic
copies. To see this, any non-prescribed intersection would
admit a rational choice of the segment parameters: they
solve rational linear equalities with rational box bounds,
and excluding a given endpoint is an open rational
inequality in a coordinate. Multiply by a sufficiently
large m. Each rational point of a long envelope is
visited by some ordering of its two step kinds, since the
integer counts used up to the point can be chosen first.
The two route orderings can be chosen independently.
Their intersection would violate the exact site count.
A segment and its own periodic copy cannot produce an
unintended intersection since its coordinate widths
are at most two in period-four units. The same width
bound holds for each parallelogram. The envelope statement
also has a separate exact rational check: 405 pair/shift
systems, 12 nonempty systems, all the stipulated vertices.

Distinct incident envelopes have tangent cones meeting
only at zero; an intersection of ray directions would
otherwise give a nontrivial common segment. They thus have
fixed positive angular separation at the common vertex.
Disjoint nonincident envelopes have fixed positive
torus distance. These facts also hold for a scaled period L,
after using the appropriate factor L/4. All near-minimum
paths lie within O_K(1) of their own scaled envelope,
by the count and exceptional-step bounds. Along a given
path every step except O_K(1) advances a distinguished
coordinate by one (with a fixed sign). Clamping the
counts of allowed steps to the limiting envelope's box
changes the projected progress by O_K(1).

Two consequences will be used below. First, there are
only O_K(1) extra high 18-neighbour links. Between
different routes a neighbour pair is confined to O_K(1)
of a common branch endpoint, and each route has only
O_K(1) sites within that distance by its distinguished
coordinate. On the same route a neighbour pair must
have path indices differing by O_K(1): the distinguished
coordinate span is at most L/2+O_K(1), so a physical
neighbour cannot result from wrapping around that
coordinate. If there is no exceptional step between the
two indices the difference is exactly one. Thus any
same-route extra link is within O_K(1) steps of an
exceptional location. The O(K) off-carrier sites add at
most O(K) links by the finite neighbourhood degree.
All high-face links lie among these extras and the O_K(1)
exceptional steps. In particular there is no face winding
when L is large, and the largest high-face component has
bounded size depending on K.

Second, the fixed branch voltage interpolation on the
ideal graph defines a uniformly Lipschitz periodic correction
on the whole envelope union, not only on one chosen route.
Use the distinguished coordinate as progress on each
set; the potential is proportional to progress between
the two branch voltages with the prescribed affine jump.
Subtract the affine spatial potential. It is consistent
at all junctions, and the distance and angle statements
give the ambient Lipschitz bound between sets. Hence on
every physical near-minimum carrier the corresponding
interpolating values, after subtracting the affine term,
are O(L|e|) in size and Lipschitz with constant O_K(|e|).
Indeed each site differs in position by O_K(1) and in
voltage by O_K(|e|) from the scaled envelope estimate.
The additive comparison error preserves a Lipschitz
bound on distinct integer sites, whose torus distance
is at least one.

## 4. In exact period-four multiples there are no extra links

For L=4m and m≥4 consider an exact minimum, and let H
be its prescribed six-path graph with n high sites. H is
connected of cycle rank three and its winding map is
injective. Suppose a further physical link f were
present. The connected graph H+f then has one-dimensional
winding kernel in its cycle space. A nonzero kernel
circulation has nonzero coefficient at f, since H has
no kernel.

Split the H paths at the endpoints of f. If the kernel
circulation used any resulting interval of length greater
than one, deleting a link on that interval would reduce
cycle rank by one and remove the kernel (the link is not
a bridge because the circulation uses it). Prune the
remaining dangling interior sites of that interval.
The resulting smaller carrier would still have rank-three
windings, contradicting minimality. Thus the kernel
circulation, except for f, uses only length-one intervals.
For current balance those intervals must connect the
two endpoints of f. Since each entire H path has length
at least four and has at most two splitting points, no
length-one chain can connect two distinct original branch
vertices along a path. It follows that either the endpoints
of f are adjacent on the same path (so there is no extra
physical link), or they are the first neighbours on two
distinct paths incident at one branch. The special case
where one endpoint is already the branch also duplicates
a prescribed first link.

For the second case, inspection of the signed-step table
shows that the two first neighbours always differ by two
in at least one physical coordinate. Indeed each pair of
incident path bundles has this property at each branch,
for both choices of a long-path step. They cannot be
18-neighbours for L≥16. Thus all links of the high graph
are prescribed; no high faces occur because all steps
preserve parity. For m=1,2,3 the same conclusion follows
from the finite exhaustive route check: 8, 216 and 8000
distinct anchored configurations, respectively. This is
an exhaustive check of the classified configurations, not
an exhaustive scan of all masks of those sizes.
It follows that the series-winding graph for all exact
period-four multiples is exactly the one computed in
[the size–contrast crossover](joint-crossover.md), with
reduced tensor Q_s/L². The same envelope disjointness
means the occupied set determines the sequence on each
long path (there is one point at every distinguished
coordinate), giving the stated distinct count.

## 5. Uniform continuum estimate for bounded excess

In the near-minimum class the full graph reduced energy
is at least the prescribed-path energy. As before face
steps vanish on compatible assignments, and a nonalternating
diagonal step across an edge is tied by the local two-face
path. By the length estimates in §2, the prescribed-path
normalized energy is
\(L^{-2}(e^\top Q_s e+O_K(|e|^2/L))\).
For the upper trial use the prescribed interpolating
high voltages just described. Extend their Lipschitz
periodic correction to off-carrier sites by the
infimum-of-cones formula. Make the values constant on
each high face component in the lift. Bounded component
sizes and O_K(1) face links mean this changes only
O_K(1) values by O_K(|e|) and the correction remains
uniformly Lipschitz. The finite extra links and
modifications thus cost only O_K(|e|²) additional energy
before normalization. This proves the reduced graph
estimate.

For the continuum lower bound, the proof of the
[joint crossover](joint-crossover.md#3-lower-bound-add-the-ambient-term-without-using-energy-twice)
uses the periodic identity that separates ηL³|e|² from
the gradient correction energy. It applies verbatim with
constants depending on K: the high sites and alternating
tubes have volume O(L), face components have bounded
size, and the local trace and transverse-energy constants
are uniform. Substitute the reduced graph lower bound.

For the upper bound the logarithmic localization is
around the **actual carrier routes** and the at most K
additional sites, not the two-dimensional envelope sets.
The arclength of their lifted polygonal union is O(L).
Cover each route by one ball per arclength r (and a
bounded number at endpoints). Its r-neighbourhood
then has volume O(Lr²+r³) even for rapidly interleaved
routes, rather than an estimate with one ball per bend.
The extra sites cost only O_K(r³). Apply the same periodic
Lipschitz extension and log cutoff as in the crossover
proof with outer radius L^(1/2). This again gives
O_K(η|e|² L³/log L) low-phase overhead before
normalization. The local tapered contact trial adds the
sharp square-root reduced-path cost and O_K(η L|e|²)
axial/patching costs. Its inputs have the uniformly
Lipschitz high corrections from §3 and from the
off-carrier extension. Dividing by volume and combining
the two inequalities gives (1). All errors are quadratic
in e, so the uniform directional estimates imply the
operator-norm version.

The assumptions K fixed, windings defined by physical
lifts and originally **exact** cubic contacts are
essential to the stated error estimate. In particular
this proof neither assumes nor establishes a common
coefficient for arbitrary high-phase morphologies of
comparable volume.

## Relation to periodic-net results

The count of 15 abstract rank-three minimal-net graphs is
classical; see [Bonneau, Delgado-Friedrichs, O’Keeffe and Yaghi (2004)](https://doi.org/10.1107/S0108767304015442),
crediting Beukemann and Klee (1992). The short-core certificate
recreates the abstract list rather than claiming its novelty.
[Alex and Grosse-Brauckmann (2023), Theorems A and 2.6](https://doi.org/10.1007/s00454-023-00576-z)
study Euclidean Steiner length, obtaining the degree-three
simple quotient for a prescribed lattice and the K₄/srs
minimizer with body-centred cubic period lattice when optimizing
Euclidean length at fixed volume. Here the period is fixed
simple-cubic, the lattice length is the integer 18-step norm,
and the estimates concern contact-driven continuum energy
and a mod-four site count rather than Euclidean Steiner
length. The network topology and reference precedents do
not by themselves imply the transport result.

## Reproduction

The [exact checker](rigid_carrier_check.py) provides the
rational envelope intersection test, exhaustive classified
small route families, and independent integer/rational
graph checks of interleaved and rotated paths through
period 1024. It uses the existing standard-library graph
checker and no physical solver.

~~~sh
set -o pipefail
python3 -B rigid_carrier_check.py | cmp - rigid-carrier-check.txt
~~~

The analytic bounds establish the uniform result for all
near-minimum masks in the promise class, not a fitted
extrapolation from the finite controls.
