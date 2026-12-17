# A partial core creates two transport scales on one edge

Research draft, not peer reviewed. This continues the
[rounded multi-terminal contact law](rounded-multiterminal.md).
It is a continuum result about a specified tubular geometry.
It does not assume a general manufacturing-error distribution.

## 1. Partial rather than all-or-nothing bridging

Use an active edge of the fixed polyhedral tiling with high
angular groups θ_i, low gaps φ_i, M=diag(θ_i), and angular
cycle Laplacian
$$
     z^\top L z=\sum_i (z_{i+1}-z_i)^2/\phi_i .
$$
Inside r<λR(t) choose a fixed planar core shape in the unit
disk and scale it radially by λR(t) at every axial position.
Leave the outer sectors unchanged. A **partial bridge** assigns
the high terminals to a partition P. In the core there is a
connected Lipschitz high component for each class, meeting all
and only its terminal arcs. Different components have
positively separated closures. Near the disk rim the high
domains match the original high sectors in a fixed radial
collar. Such a collar is a convenience for controlled trace
extension. In particular a single pair can be bridged with
other terminals isolated: run a thin connected interior
corridor between the pair and let the others occupy only their
own outer collars. The assumptions concern realizable
partitions, not crossing disjoint connections in a planar disk.
We also allow the pure gap as an all-singleton limit, with
the whole core low.

Put T=log(1/λ), ε=√η, and suppose T→∞, εT→0.
For class C in P write \bar z_C for the θ-weighted mean of its
terminals and define
$$
   z^\top B_P z
      =\sum_C\sum_{i\in C}\theta_i(z_i-\bar z_C)^2,\qquad
   D_P=T^{-1}B_P+\eta T L.                                      \tag{1}
$$
Both matrices are graph Laplacians with nonnegative link
weights. The first is a complete graph inside each class,
with pair weight θ_iθ_j/Σ_(k∈C)θ_k. The second connects
successive terminal groups, including the two contributions
when there are only two high groups.

**Local theorem.** The actual transverse energy based on the
outer high-sector means z is bounded below by (1−o(1)) zᵀD_Pz.
There is a transverse trial attaining at most
(1+o(1)) zᵀD_Pz with those prescribed constant outer high
values and the usual angular interpolation. Its axial taper
cost is o(zᵀD_Pz). These relative estimates hold uniformly
in the outer vector, including vectors almost constant on
each class. Thus the same physical edge has modes of order
1/T and modes of order ηT. If the class constraint is exact,
its weak angular energy remains at leading order. Merely
assigning one scalar to the original fractional matrix
cannot in general recover these two orders.

**Global theorem.** Make such edits independently on the
finitely many active edges of a fixed tiling, with
min_j T_j→∞ and max_j εT_j→0. For an e orthogonal to the
original high face windings, define G_e(D) by the
face-compatible minimum on lifts, with matrix (1) on each
edge and its own T_j. If some full original edge-or-face
winding pairs nontrivially with e, then k(e)∼G_e(D).
Without such a winding the scale is η for fixed e≠0.
Different core shapes meeting the same partition hypotheses
give the same leading matrices. At common T the two
graphs in (1) give a simple topological hierarchy.

## 2. Disk terminal bounds; no commuting matrices needed

Let h be the vector of nominal high means on the core's
outer circle, and let \bar h be its θ-weighted mean over
all terminals. Up to fixed constants the core energy is
bounded below at given means by
$$
  \sum_C\sum_{i\in C}\theta_i(h_i-\bar h_C)^2
       +\eta\sum_i\theta_i(h_i-\bar h)^2 .                        \tag{2}
$$
For the first term, use the fixed high component's Poincare
and boundary trace estimates to compare each incident arc
mean with a single interior average, and then minimize over
that average. For the second, the disk coefficient is at
least η, and the homogeneous Fourier trace inequality of
the rounded law applies. Since each estimate is bounded
by a fixed multiple of the same energy, so is their sum.
Scaling the core radius in two dimensions does not change
either constant. For a pure gap omit the first term.

For the upper bound in the disk let the full angular trace
be constant at the terminal values and linear in the gaps.
First take h constant on each class. Prescribe its class value
on the corresponding fixed high component; these prescriptions
and the circular trace extend as a Lipschitz function. Indeed
different high closures are separated, have their only
near-rim portions in the fixed radial collars, and there the
circle trace departs from the class value at most linearly
in angular distance to the corresponding arc. Extend the
combined data by a Lipschitz extension. The high gradient
is zero and the low energy is bounded by a constant times
the second term of (2). For the within-class mean-zero
remainder extend its angular interpolant by a radial
power one, which costs at most a constant times the first
term. Superposition, and the bounded norm of the weighted
projections, gives a fixed multiple of (2). In the annulus
the usual angular-sector trial glues to this disk trial.

Now write y=M^(1/2)h, \(A=M^{-1/2}LM^{-1/2}\), and
let P be the orthogonal projection in y-space onto
class-constant terminal vectors. Thus M^(1/2)1 is in
its range; common constants may be removed.
Use log-radius coordinate τ∈[0,T] and then s=τ/T.
Multiplying the annulus-plus-core energy by T gives the
lower bound (up to the stated annular factors)
$$
 J=\int_0^1(|y'|^2+\delta^2 y^\top A y/(1+C\eta))\,ds
       +cT|(I-P)y(1)|^2+c\eta T |\Pi_0 y(1)|^2,                 \tag{3}
$$
where δ=εT and Π₀ projects off the common constant.
The analogous upper construction has radial mass bounded
by 1+Cη, angular matrix exactly A, and fixed upper
constants in the terminal terms.

Let Z=y(0), Z_C=PZ and Z_D=(I-P)Z. With J_rad the radial
plus first terminal term in (3), Cauchy–Schwarz and the
fundamental theorem give
$$
 |Z_D|\le (1+C/T)\sqrt{J_{\rm rad}}.
$$
Also the L²_s distance from y to Z_C is at most
|Z_D|+√J_rad. Therefore
$$
 \delta|A^{1/2}Z_C|\le
 (1+C\eta)\sqrt{J_{\rm ang}}+C'\delta\sqrt{J_{\rm rad}} .
$$
Applying the Euclidean norm to these two inequalities shows
that |Z_D|²+δ² Z_CᵀA Z_C is at most
(1+O(T⁻¹+δ+η)) times J. Because \(A\) has only its
constant kernel, all matrix norm constants are fixed and
the estimate includes nearly compatible inputs. The same
target changes by a relative 1+O(δ) if Z_C is replaced by
Z in its angular term: expand the cross term and bound it
by Cδ(|Z_D|²+δ² Z_CᵀA Z_C). This proves the lower
version of (1).

For the upper trial take y(s)=Z_C+(1−s)Z_D, with no
within-class difference at the core boundary. Its scaled
radial and angular costs are bounded by that same target
times 1+O(δ+η). The core cost is at most
CηT |Π₀ Z_C|² ≤ (C/T)δ² Z_CᵀA Z_C, since A is
positive on the constant-orthogonal subspace. The
annular axial taper energy is at most
C|Z_D|²/T², using the e^(−2τ) factor from radial area;
the scaled disk has axial cost at most
Cηλ² |Π₀ Z_C|², because its chosen high gradient
vanishes. Both are lower-order relative to (1).
This directly proves the matrix asymptotics even when the
class projection and A do not commute.

## 3. From the local law to a hierarchy in the cell

The [fixed unmodified remnants](rounded-multiterminal.md)
give the same face and full-length outer-arc error
bounds for this edit. Sum the local transverse lower
bounds, transfer to face-compatible graph assignments in
the weighted norm and use the disjoint high-remnant
energy. The operator norms of (1) tend to zero, so this
transfer changes the lower graph value by 1+o(1).
For the upper field use (local) wall interpolation and the
fixed low exterior construction. The axial error is o of
the local graph form. The graph assignments stay bounded
independently of the ratios by the ordered-gap current
argument in the rounded law, since (1) is a Laplacian.
The exterior O(η) term is negligible whenever the
full-edge graph has a contributing winding: each
ηT_j/η tends to infinity and the fixed all-edge minimum
is positive. Otherwise choose the edge-compatible
constant assignments, giving order η. This proves the
global theorem without assuming a spectral alignment of
different edges.

For common T denote the spans of winding vectors of
the face graph, the face-plus-partition-link graph, and the
full face-plus-edge graph by S_F⊂S_P⊂S_E. The original
face windings give order-one response. On S_F orthogonal
the intermediate orders are 1/T when partition links add
a contributing winding, and ηT when only the full angular
graph contributes. More precisely for the whole tensor the
eigenvalue counts at scales 1, 1/T, ηT, η are respectively
$$
   \dim S_F,\quad \dim S_P-\dim S_F,\quad
   \dim S_E-\dim S_P,\quad 3-\dim S_E.
$$
For a general-direction lower bound use the unconstrained
high cell averages on the remnants. Adjacent high-face
differences cost order one by the face trace estimate.
For each high-sector group compare its outer mean to the
average of a representative high cell in that group,
using the contained high-face paths and the same trace
bound. This yields a fixed-factor lower bound by the
minimum with face weights one, class-link weights 1/T
and angular links ηT (the latter two weights are ≤1).
For an upper bound choose lift-compatible assignments on
the respective winding-orthogonal spaces and use the
sharp local trial. These choices can be made linearly
in e by a fixed forest. The eigenvalue count follows
by the variational eigenvalue principle and the ambient
bound η|e|². It does not identify eigenvectors with
winding-span directions in arbitrary geometries.
There cannot be four different orders within one
three-dimensional tensor.

## 4. Genuine 3D test: a fast diagonal but slow antidiagonal

In the earlier period-two alternating prism, at every
even planar vertex the vertical junction has four
equal nominal high sectors, circled as in
[the incidence generator](multiterminal.py).
Bridge the first and third in that cyclic order and
leave the other two as singleton classes. This is one
opposite pair per edge, not both crossing pairs.
Its core can be made by joining the opposite collars
by a thin diametric rectangle, leaving the other two
in outer collars only. For example scale the disk to
radius one and orient the chosen pair about the ±x axes.
Use the four nominal high collars for r≥1/2; a rectangle
|x|≤3/4, |y|≤1/16 joins exactly those two. The other two
collars stay at positive distance. Use a pure gap at
all two-terminal active edges. There are no original
high faces.

The strong pair weight per length is π/8, prior to the
factor 1/T. In each of the two vertical layers its two
lifted links form a single circuit winding (2,2,0).
With unit links the exact normalized strong energy is
(e_x+e_y)²/2. The antidiagonal direction (1,−1,0) and
vertical direction have zero strong energy. Restrict
the weak graph to the corresponding strong-compatible
assignments. With weak angular weights normalized by 4/π,
the quadratic values on (1,−1,0) and (0,0,1) are
5 and 2+√2, and the mixed term is zero, from the exact
graph solve. The upper and lower weak coefficients
indeed use those constrained assignments: after dividing
by ηT the strong penalty tends to infinity as
1/(ηT²), and a bounded finite-dimensional minimizing
sequence has a strongly compatible limit. Boundedness
again follows from the graph current argument. Therefore
the exact leading directional results for unit vectors are
$$
 \begin{array}{ll}
 e_+=(1,1,0)/\sqrt2: & k(e_+)\sim \pi/(8T),\\
 e_-=(1,-1,0)/\sqrt2: & k(e_-)\sim (10/\pi)\eta T,\\
 e_z=(0,0,1): & k(e_z)\sim [4(2+\sqrt2)/\pi]\eta T .
 \end{array}
$$
Thus the same partial feature can accelerate one direction
without accelerating the other in-plane direction.
In this fixture the three eigenvalues have orders
1/T, ηT, ηT; the directional constants above do not
assume exact continuum eigenvector alignment at finite
contrast or radius.

Reproduce the [symbolic and exact graph controls](partial-bridge-check.txt)
with Python and SymPy (1.14 tested):

~~~sh
set -o pipefail
python3 -B partial_bridge_check.py | cmp - partial-bridge-check.txt
~~~

The check constructs the lifted strong links, contracts
them only in compatible directions and verifies the
exact weak stationarity equations. It also verifies
that the angular and partition matrices fail to commute
for an adjacent-pair plug. The analytic proof treats
that case and does not use a 2D reciprocal identity.
No priority, continuum simulation or experiment is claimed.
