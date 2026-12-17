# A sparse bridge carrier in an exactly half-filled composite

Research draft, not peer reviewed. The sparse carrier occupies only
O(L) of L³ unit volumes. Here its ambient matrix has a fixed,
nonzero concentration of high inclusions. The result is an
additive continuum law, not a rule that adds the conductivities
of two arbitrary interpenetrating networks.

## 1. Dense background with a cleared carrier corridor

Let d be a fixed positive integer, and take superperiod L
divisible by four and by d. In every primitive d-cube
of a simple-cubic array place one centered high sphere of
radius \(r=d(3/(8\pi))^{1/3}<d/2\), so the reference array
has high volume fraction exactly one half and a fixed
positive gap between spheres. Shift the primitive grid so
its box vertices have voxel coordinates of fractional
part 1/2. The reference phases have coefficients 1 and η.

Choose an exact-minimum rank-three cubic carrier of period
L and clear the reference high spheres whose centers lie
within a sufficiently large **fixed** distance of its
polygonal paths. This removes O(L) spheres by an
arclength-neighbourhood count. In the cleared region put
the sparse cubic carrier with the
[same-type alternating-edge edits](rounded-crossover.md),
with T=log(1/λ)→∞ and η→0. Small central low cavities
are allowed inside the carrier's original high cubes.
Choose the removed set conservatively, so all surviving
spheres stay outside the carrier's fixed-width star,
tube and blending region. Spheres remain separated from
one another. Let V_C=O(L) be the carrier's high volume
including its edits. Restore the global high fraction to
**exactly one half** by adjusting all surviving sphere
radii to a common r_L satisfying
$$
       \frac{4\pi r_L^3}{3}
       =\frac{L^3/2-V_C}{\,\text{number of surviving spheres}\,}.
$$
Since the adjustment changes primitive volume by O(L⁻²),
\(r_L=r+O(L^{-2})<d/2\) for all large L. There is no
overlap with the cleared carrier. Define the periodic
reference array for comparison to have radius r_L
and **all** sphere sites filled.

Let B_r be the scalar effective conductivity of the
perfect-conductor-sphere reference problem with low
coefficient one, i.e. the minimum normalized low
Dirichlet energy over affine-periodic fields constrained
to be constant on each sphere. It is scalar by cubic
symmetry and \(0<B_r<\infty\). For this half-filled separated array one explicit bracket is
$$
             4\ \le\ B_r\
               \le\ 1+\frac{3/2}{1-3/\pi}<35.                    \tag{1}
$$

**Theorem.** Let \(Q_s=(4/5)I+(2/5)ss^\top\) be the carrier
tensor, and let w be its gap or bridge multiplier
\(\sqrt\eta\tanh((4/\pi)\sqrt\eta T)\) or
\(\sqrt\eta\coth((4/\pi)\sqrt\eta T)\), respectively.
Then in the simultaneous limit,
$$
   \mathcal K_{\rm dense}
       =\eta B_r I+\frac{w}{L^2}Q_s+
                    o\!\left(\eta+\frac{w}{L^2}\right).           \tag{2}
$$
The error is in operator norm with no prescribed relative rate
among L, η and T. The separated high spheres contribute
to the ambient coefficient, not a new high-winding mode.
A slow channel with a vanishing share of the **total**
high material can therefore still control the leading
tensor enhancement at a fixed 50% high volume fraction.

## 2. Periodic reference field and flux estimates

Write \(U_b=e\cdot x+u_b\) for the d-periodic corrector
in the reference array of radius r_L and coefficient a_b.
Normalize the periodic correction to mean zero. It is
also the minimizing corrector in the L supercell by
averaging translations of any competing correction.
The reference normalized energy is k_b(e). By tube-free
boundary separation one can choose an affine-periodic field
which is constant on each sphere and has bounded gradient
outside. It follows that k_b(e)≤Cη|e|² and
\(\|u_b\|_{H^1(\mathrm{primitive})}\le C|e|\), since
the minimum coefficient is η.

One needs a stronger bound on the flux than this energy
estimate alone would provide. In a high sphere let
\(v=U_b-\mathrm{avg}_{\mathrm{sphere}}U_b\).
Extend it into a neighbouring fixed-width low collar and
cut it off to zero there, with gradient norm bounded by
\(C\|\nabla U_b\|_{L^2(\mathrm{sphere})}\).
For example reflect radially from a fixed inner spherical
collar to the outer collar, use a smooth radial cutoff,
and apply the sphere Poincare estimate to control the
cutoff term. The collars of different spheres are
disjoint with fixed positive separation for all r_L.
The variational equation tested against this extension
then gives
$$
   \|\nabla U_b\|_{L^2(\mathrm{sphere})}^2
       \le C\eta\, |e|\,\|\nabla U_b\|_{L^2(\mathrm{sphere})}.
$$
Thus the periodic divergence-free reference flux
\(j_b=a_b\nabla U_b\) has
\(\|j_b\|_{L^2(\mathrm{primitive})}\le C\eta |e|\)
in **both** phases. In the low phase this follows
from the original H¹ bound, and in the high phase from
the preceding test. The constants are uniform for radii
in a fixed sufficiently small interval about r.
This improvement prevents an O(1) cost estimate per
removed high sphere when crediting the background.

At fixed radius, \(k_b(e)/\eta\) increases to the
perfect-conductor minimum by weak compactness and
the trial using constant sphere values. The small
radius adjustment does not affect the limit
uniformly in η: a radial bi-Lipschitz change in the
fixed separated collar maps r to r_L, fixing the
outer collar. It preserves periodic affine jumps,
maps phases exactly and distorts gradient energies by
\(1+O(|r_L-r|)\), including when the contrast is large.
Thus \(k_b(e)=\eta(B_r+o(1))|e|^2\).

For (1), the lower limit of the isotropic
[Hashin–Shtrikman lower bound](https://doi.org/10.1063/1.1728579)
at phase fraction 1/2 is \(1+3(1/2)/(1-1/2)=4\).
For an elementary upper trial, surround each sphere by
the shell to radius R=d/2. Inside the sphere prescribe
the center's affine value. In the shell use the
degree-one harmonic radial interpolation,
with nonconstant amplitude
\(g(\rho)=R^3(\rho-r^3/\rho^2)/(R^3-r^3)\)
multiplying \(e\cdot\omega\), and use the affine field
outside the outer spheres. The shells meet only at null
boundaries, with agreeing affine trace. The shell energy
is its outer boundary flux pairing,
\((4\pi/3)|e|^2 R^3 (R^3+2r^3)/(R^3-r^3)\).
Adding the remaining affine region and dividing by d³
gives the stated upper bound, since \(r^3/R^3=3/\pi\).
This is a bracket, not an exact evaluation of B_r.

## 3. Lower: subtract a reference flux, not a reference field

Let a be the new coefficient, after the corridor clear
and insertion. For any affine-periodic U use the exact
dual residual identity with the divergence-free j_b:
$$
 \int a|\nabla U|^2
 =L^3 k_b(e)+\int(a_b^{-1}-a^{-1})|j_b|^2
                  +\int a|\nabla U-a^{-1}j_b|^2 .                \tag{3}
$$
The middle integral is supported in O(L) primitive
cells. Its absolute value is at most \(C\eta L|e|^2\),
using the O(η) flux norm per cell and each inverse
coefficient at most 1/η. This remains true although
a high reference sphere was wholly removed in some of
those cells.

Restrict the nonnegative residual in (3) to the
cleared carrier's alternating tubes and its disjoint
high cube remainders. They involve O(L) primitive cells.
The elementary bound
$$
 a|\nabla U-a^{-1}j_b|^2
 \ge (1-\delta)a|\nabla U|^2
          -\delta^{-1}a^{-1}|j_b|^2
$$
on that set costs at most \(C\eta L^2|e|^2\) with δ=1/L.
The retained local energy is bounded below by the
same sharp rounded contact graph proof as in the
unfilled carrier, with coefficient approaching
\(w L\,e^\top Q_s e\) before volume normalization.
The lower transfer only uses those tubes and their
cleared high remnants; other background spheres
do not enter the local bounds. Central cavities are
handled by the same high annulus reflection.
Thus (3) gives the lower half of (2), not an
unjustified sum of two competing lower bounds.

## 4. Upper: keep the correction constant on every background sphere

Use the same carrier graph voltage assignment as in the
[rounded sparse law](rounded-crossover.md), with an
absolutely Lipschitz periodic correction Ψ on its
occupied sites and the same uniform extension from
those sites to the whole torus. Its size is
O(L|e|). Cut it off logarithmically around the actual
carrier curve, equal to one on a large enough fixed
neighbourhood and zero beyond \(R=L^{1/2}\), using
p=χΨ. The inner fixed radius is larger than all
star/patching scales and a primitive cube diameter.

Modify **this added correction**, not U_b, before
adding it in the dense background. For each reference
sphere with center c choose a smooth cutoff θ_c
supported in a small fixed-width collar and equal to
one inside the sphere. Their supports are disjoint.
Set
$$
    Pp(x)=p(x)+\sum_c\theta_c(x)\,[p(c)-p(x)] .
$$
It is constant on every reference high sphere and
periodic. Counts include even the reference spheres
which will be absent in the new mask. The low-matrix
gradient estimate of the log cutoff remains the same
up to a constant. Indeed on a support collar the
difference |p(c)−p(x)| is bounded by a fixed-distance
oscillation of p. At distance r from the carrier,
its local Lipschitz bound is
\(C |e|[1+L/(\max(r_0,r-C)/\log R)]\)
in the cutoff neighbourhood, and zero far outside.
The carrier's r-neighbourhood volume is O(Lr²+r³);
dyadic shells thus give
\(\int|\nabla Pp|^2=O(L^3 |e|^2/\log L)\).
The fixed-width enlargement does not change that
order. Crucially its gradient on the reference high
spheres is zero, not merely bounded.

The background flux has zero pairing with this periodic
correction. Therefore V=U_b+Pp satisfies
$$
  \int a_b|\nabla V|^2=L^3 k_b(e)+
          \int a_b|\nabla Pp|^2
     \le L^3 k_b(e)+C\eta L^3 |e|^2/\log L .                      \tag{4}
$$
Outside a fixed carrier patch the actual coefficient is
no larger than the reference coefficient, and V is an
admissible far field. Inside the fully cleared carrier
patch use the explicit local star and rounded-contact
trial, taking the low samples from the affine field plus
Ψ. In a blending annulus outside all carrier high
material and tubes, Pp and Ψ differ by O(|e|) and
their gradients are bounded by C|e| since χ=1
near all their local supports. The reference correction
u_b has controlled H¹ norm in each primitive cube,
and only O(L) such cubes are involved. The low
blending charge is thus O(η L |e|²), allowing
u_b to be merely H¹ rather than pointwise smooth.
The local angular and axial costs of the carrier are
\(w L\,e^\top Q_s e+o(wL)|e|^2\). If it has central
cavities, use the same trial, whose energy can only go
down under that local coefficient reduction.
Together with (4) and the lower bound this proves (2).

## 5. Scope and reproducibility

The positive-volume reference spheres are isolated;
this theorem does not claim a single connected high
phase after adding them. With positive bridges the
carrier high component winds in all three directions;
for gaps the nominal carrier graph winds but an actual
high spanning component is not asserted. A low component winds
in all directions: take axial center lines at the
primitive grid's transverse box edges, avoiding
all spheres by radius separation; the O(L) carrier
buffer cubes forbid only O(L) transverse pairs,
while \((L/d)^2\) pairs per plane are available.
A common good lattice triple exists for large L by
the same union count as in the sparse example.

In particular one may insert the two
[equal-topology rounded carrier designs](equal-topology.md)
with their own already balanced carrier volumes.
Then the retained spheres, cleared corridor and adjusted
radius r_L are identical between the designs, and the
total high fraction is exactly 1/2 in each. Their
statistical difference remains confined to the tiny
bridge and compensation regions; at parameters where
w/L²≫η their ratio is unchanged to leading order.
Having a fixed high fraction alone therefore does not
remove the sparse-neck sensitivity. Connectivity of
the added filler itself is a separate geometry issue.

Periodic spherical conductivity is a classical
problem; see, e.g.,
[heat conduction through periodic arrays of spheres](https://www.sciencedirect.com/science/article/pii/0017931083900510).
Here the background response is kept as its own
perfect-inclusion constant, not approximated by a
fitted formula. The
[checked output](dense-background-check.txt) reproduces
the shell trial and exact half-volume packing and
low-line buffers at representative finite periods
with Python, SymPy and mpmath:

~~~sh
set -o pipefail
python3 -B dense_background_check.py | cmp - dense-background-check.txt
~~~

No dense-cell continuum computation, experimental test
or priority claim is inferred from these packing checks.
