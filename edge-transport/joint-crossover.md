# A joint size–contrast transition on the sparsest cubic carriers

Research draft, not peer reviewed. This is a continuum variational
result for exact cubical contacts. It is not a numerical simulation
of a macroscale specimen, and it does not apply to fixed-radius
fabrication defects that open or bridge the contacts.

## 1. Main result

Take the minimal three-winding cubic masks from
[the exact sparse carrier theorem](sparse-carriers.md). Use the
path orders described below, with period L→∞, conductivity 1 on
the high cubes and η∈(0,1] on the low cubes. Denote their periodic
continuum transport by k_(L,η)(e) in direction e, with the
[usual affine-periodic energy normalization](README.md).
Then
$$
 k_{L,\eta}(e)=
   \eta |e|^2+\frac{\sqrt\eta}{L^2}\,e^\top Qe+
   O\!\left(|e|^2\left[\frac{\eta}{\log L}
                        +\frac{\sqrt\eta}{L^3}\right]\right),
 \qquad
 Q=\frac45 I+\frac25\boldsymbol1\boldsymbol1^\top.                 \tag{1}
$$
The constant is uniform in η, L and e for sufficiently large L.
In particular the ambient low-phase conductivity and the edge
network contribute **additively**, and the first term is not
multiplied by an unknown constant or suppressed by the geometry.

The eigenvalues of Q are 2 in the direction (1,1,1) and 4/5
in its orthogonal plane. If ηL⁴ tends to τ∈(0,∞), the effective
tensor divided by η tends to I+Q/√τ. If ηL⁴ tends to infinity it
tends to I, and if ηL⁴ tends to zero the tensor divided by
√η/L² tends to Q. In the last two statements the quantities
being divided are the full tensors. This makes explicit why a
fixed-mask square-root law by itself cannot identify the
dominant term of a growing-cell experiment.

## 2. Geometry and the finite electrical part

Use the four branch sites and chord windings in the sparse carrier
theorem. Let L=4m+r. For r=1,3 take the [symbolic odd block orders](verify_odd_carrier_faces.py).
For r=0 use the six rows in the following table; add the indicated
changes for r=2. A superscript x denotes x consecutive copies
of a step. The symbols in order X,Y,Z,U,V,W,J,K are
(1,−1,0), (−1,−1,0), (−1,0,−1), (1,1,0), (0,1,1),
(1,0,−1), (0,−1,1), (0,−1,−1).

| Path | r=0 | r=2 |
|---|---|---|
| 01 | X^m | X^(m+1) |
| 02 | Y^m Z^m | Y^(m+1) Z^m |
| 03 | U^m V^m | U^m V^m (1,0,1) |
| 12 | W^m | W^m |
| 13 | J^m | J^(m+1) |
| 23 | Z^m K^m | Z^m K^(m+1) |

These paths have the same displacements and minimal site
budgets as before. There are no high faces in even periods,
and at most three in odd periods, with no face winding.
In every residue class the stable straight blocks have
length m+O(1) and starts within O(1) of the r=0 blocks
scaled from period 4m to L. Additional blocks have bounded
length. In particular the lifted path lengths, in the
order of the table, satisfy
$$
 (t_{01},t_{02},t_{03},t_{12},t_{13},t_{23})
   =\frac L4(1,2,2,1,1,2)+O(1).                                  \tag{2}
$$

The r=0 blocks, divided by L, give a fixed rational polygonal
graph Γ in the unit torus. Its only intersections between
distinct pieces are the stipulated branch or bend vertices.
Indeed a further intersection, including a periodic-shift
intersection, is the solution of rational linear equalities
and interval bounds in the two segment parameters. If it
exists other than at a permitted junction, one such
intersection has rational parameters: remove the permitted
endpoints by strict inequalities on the appropriate
parameters, and use rational points in the resulting
rational affine set. Some L divisible by 4 then represents
that intersection as the same voxel on two distinct paths
or two distinct locations of one path. This contradicts
the exact minimality and count of the explicit r=0 witness.
The same argument excludes an overlap of nontrivial
subsegments; choosing another rational point removes the
permitted junction. At an actual junction any two directions
pointing away from it differ by a fixed positive angle.

A useful consequence is that all but O(1) of the physical
high 18-neighbour links are prescribed path links. On a long
straight block only consecutive sites can be neighbours:
its displacement is a multiple of its fixed diagonal step,
and the block length is less than L/2. Disjoint normalized
closed blocks are separated by a positive torus distance.
Blocks meeting only at an endpoint can have nearby
physical sites only within O(1) of that point since the
angle is bounded below. The O(1) short blocks also lie
within O(1) of these junctions. This bounds the number
of off-path neighbour links independently of L.

For the path graph let W_ab be the chord winding in the
sparse theorem and W=0 on all star edges. For z affine-periodic
on its lift, fix reference values L u_a at the four displayed
branch sites. With unit weights on the path steps, the minimum
un-normalized energy for these reference values is
$$
 \sum_{a<b}\frac{L^2}{t_{ab}}
       (u_b-u_a+e\cdot W_{ab})^2.
$$
This follows by Cauchy–Schwarz along the individual paths
and is attained by linear interpolation of the potential
in step number. Put l=(1,2,2,1,1,2), so (2) implies the
minimum is L times the minimum of
4Σ_(ab) (u_b−u_a+e·W_ab)²/l_ab, up to O(|e|²).
For e=(x,y,z), fixing u₀=0 gives the minimizing one-period
values u₁=(x−y)/5, u₂=(−3x−y−z)/5, u₃=(x+3y+z)/5.
Substitution gives eᵀQe; this identity is checked in rational
arithmetic.

Let G_L be the actual reduced alternating-contact graph
energy divided by L³, with each connected high face
component constrained to be equipotential in the lift.
Its un-normalized energy for any such potential is at
least the imposed-path energy. A face step makes zero
contribution, as does a diagonal step about a nonalternating
edge with another high quadrant: that diagonal is
connected by a two-face path. Every other prescribed
diagonal link contributes its actual contact energy.
Consequently
$$
   L^3G_L(e)\ge Le^\top Qe-O(|e|^2).                              \tag{3}
$$

For the opposite estimate, assign z_i on the high sites by
the path interpolation of the fixed minimizing u_a above.
This is affine-periodic and well-defined by the site
count; intermediate sites of distinct paths do not coincide.
The periodic correction ψ_i=z_i−e·i has size O(L|e|) and
Lipschitz constant O(|e|) on the torus of period L. To see
the latter, on Γ the limiting piecewise affine path potential
minus e·x is a periodic Lipschitz function: it is Lipschitz
on each piece, consistent at the endpoints, and the
nonincident separation and incident angle bounds give
the ambient metric estimate across pieces. Each physical
site on a path lies within O(1) of the corresponding
position on LΓ, using linear interpolation of the step
fraction between the endpoints. The physical periodic
correction there differs from the scaled limiting
correction by O(|e|), using (2) and the block lengths.
Two distinct lattice sites have torus distance at least
one, so this bounded pointwise error preserves a uniform
Lipschitz bound on the discrete set.

On every nontrivial face component make the z_i equal
in the lift by choosing one of its existing local values.
There are at most three face links and no winding, so each
individual adjustment is O(|e|), affects only O(1) high
sites, and preserves the same Lipschitz and size bounds
for ψ. The new reduced energy differs from the prescribed
path interpolation by at most O(|e|²), because only O(1)
links are added or modified and their potential differences
are O(|e|). Thus this trial gives
$$
   \sum_{\text{alternating contacts}}\Delta z^2
                    \le Le^\top Qe+O(|e|^2).                     \tag{4}
$$

## 3. Lower bound: add the ambient term without using energy twice

Let E be the un-normalized continuum energy of an
affine-periodic test field U. By periodicity,
$$
 E=\eta L^3|e|^2+
    \int(a-\eta)|\nabla U|^2+\eta\int|\nabla U-e|^2.               \tag{5}
$$
Let S be the union of the alternating tapered contact
tubes and the high cube remainders from the contact
theorem. Its volume is O(L) since the high site
number and the number of alternating edges are O(L).
Their local energy E_loc, the energy restricted to S,
satisfies
$$
 E_{\rm loc}\ge
   \frac{\sqrt\eta}{\sqrt{1+\eta/3}+C\sqrt\eta}\,L^3G_L(e).         \tag{6}
$$
In fact the sharp lower transfer in the contact theorem
uses only these tubes and high remainders. Its square-error
transfer from each outer contact mean to the corresponding
contracted high value is C times high remainder energy.
The constant is absolute here: every face component has
at most four sites and every site appears in only
boundedly many local terms. Complete the square, or use
the triangle inequality on the contact differences
followed by scalar Cauchy–Schwarz, to obtain (6).

Restrict the nonnegative residual terms in (5) to S. On
high cubes their integrand is at least (1−η)|∇U|².
On low cubes use
|∇U−e|² ≥ (1−δ)|∇U|² − δ⁻¹|e|².
Taking δ=1/L gives an error at most CηL²|e|² before
normalization. Hence
$$
 E\ge \eta L^3|e|^2
       +(1-\max(\eta,L^{-1}))E_{\rm loc}-C\eta L^2|e|^2 .
$$
Together with (3) and (6) this is the lower bound in
(1). It uses the background energy identity, not the
invalid addition of two variational lower bounds that
draw on the same energy.

## 4. Upper bound: logarithmic localization around the sparse graph

Extend ψ_i to a periodic function Ψ on the torus,
retaining Lipschitz constant O(|e|) and size O(L|e|),
for example by the infimum-of-cones extension. Let d(x)
be the physical distance to LΓ. All high cubes, contact
tubes and the neighbouring vertex stars lie within a
fixed distance of LΓ. Fix a sufficiently large constant
radius R₀ containing them well inside. For L sufficiently
large let R=L^(1/2)>R₀. Set χ=1 for d≤R₀, χ=0 for d≥R,
and χ=log(R/d)/log(R/R₀) in between. Write
V(x)=e·x+χ(d(x))Ψ(x). This is affine-periodic and
V(i)=z_i at high sites.

The volume of the r-neighbourhood of LΓ is O(Lr²+r³)
for r≤R, by covering each finite straight segment with
its cylinder and end balls, taking the period into
account. Dyadic shells hence give
∫_{R₀<d<R}d⁻² = O(L log R). It follows that
$$
 \int|\nabla(\chi\Psi)|^2
 \le C|e|^2\left( L R^2+L^3/\log L\right)
 \le C'|e|^2 L^3/\log L.
$$
The first term uses the Lipschitz bound on Ψ and
the second uses its size bound and |χ′|≤C/(d log L).
Because the correction is periodic, this implies
∫|∇V|² ≤ L³|e|²+C|e|² L³/log L.

Complete the graph values by sampling V(i) at low
cube indices. Use the explicit star and tapered contact
extension from the contact theorem on a fixed-radius
neighbourhood of LΓ. It equals the exact common tube
profile on the full alternating tubes. On the remaining
high cubes its gradient vanishes since face-compatible
local prescriptions give their common constant. On the
low remainder its unweighted energy there is O(L|e|²):
only O(L) vertex balls are involved and all local sample
differences are O(|e|), since their input points lie well
inside d<R₀. On this neighbourhood the difference of
the star extension and V is bounded pointwise by
C|e|, because the extension is between its neighbouring
sample bounds. A fixed-width Lipschitz blending annulus,
outside all high cubes and contact tubes and still inside
d<R₀, therefore costs O(η L|e|²). Outside it, use V.
The blended field is admissible; all the high energy and
the singular tube energy remain exactly those accounted
for by the local contact trial.

The tube energy from that trial is
(√η√(1+η/3)+O(η))Σ Δz², including the axial taper cost.
Use (4), add the low-region bound from V (bounded by
its full-cell energy), and normalize by L³. This is the
upper inequality in (1). The O(η/L²) correction is
absorbed by O(η/log L). Both proofs are quadratic and
uniform in e, so polarization also gives the stated
convergence of the effective tensor.

## Checks and related work

The dependency-free [exact checker](joint_crossover_check.py)
builds the four residue classes, contracts high-face
components with the correct period shifts, eliminates
degree-two chains as series resistors, and verifies
stationarity of the remaining rational graph solves.
It tests the controlling tensor Q and exact normalized
coefficients through period 1025 on representative cells.
The [fixed transcript](joint-crossover-check.txt) is
reproduced with

~~~sh
set -o pipefail
python3 -B joint_crossover_check.py | cmp - joint-crossover-check.txt
~~~

The continuum conclusion relies on the analytical local
profile, disjoint-energy lower bound and capacity cutoff,
not on extrapolation of these finite graph tests.
Logarithmic capacity and simultaneous thin/high-conducting
limits have substantial precedent; see
[Briane, SIAM J. Math. Anal. (2003)](https://doi.org/10.1137/S0036141001398666)
for small-measure high-conductivity fibres and
[Bellieud, Licht and Orankitjaroen (2014)](https://doi.org/10.1093/amrx/abt002)
for nonlinear fibre capacity. The result here concerns
discrete sparse edge-touching cubic carriers and an explicit
finite-dimensional Q, rather than a general continuum
fibrous composite. No priority claim is made.
