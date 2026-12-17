# Anisotropic grains change the edge-contact matrix

Research draft, not peer reviewed. This extends the
[scalar polyhedral contact law](polyhedral.md) to fixed
symmetric positive definite grain tensors. The axial
direction of a contact need not be an eigenvector of
either tensor. No 3D reciprocal formula is used. The
geometry, tensors, angles and period are held fixed
as the phase contrast grows.

## 1. The anisotropic law

In each high polyhedral cell use a fixed positive
definite matrix H_c, and in each low cell use η B_c
with fixed positive definite B_c. Use the same convex
face-to-face periodic tiling and affine-periodic continuum
energy as in the scalar law, but with matrix coefficients.
On a transverse angular sector of an active edge, write
\(H_{rr},H_{r\theta},H_{\theta\theta}\) for the
components of the **transverse block** in the rotating
polar frame. Similarly write \(B_{\theta\theta}\)
on low sectors. For the high groups and low gaps define
$$
\begin{split}
 m_i&=\int_{\mathrm{high\ group}\ i}
       \left(H_{rr}-\frac{H_{r\theta}^2}{H_{\theta\theta}}\right)
             \,d\theta,\\
 b_i&=\left(\int_{\mathrm{low\ gap}\ i}
                       \frac{d\theta}{B_{\theta\theta}}\right)^{-1},\\
 M&=\operatorname{diag}(m_i),\qquad
 h^\top L h=\sum_i b_i(h_{i+1}-h_i)^2,\qquad
 Q=M^{1/2}(M^{-1/2}LM^{-1/2})^{1/2}M^{1/2}.                      \tag{1}
\end{split}
$$
The integrands change at nominal grain interfaces
when the tensors change. The radial mass is the
in-plane Schur complement in (1), **not** the raw
radial component. Nor does one first take a Schur
complement in the axial direction. The angular
interpolation on a low gap is harmonic in its local
\(B_{\theta\theta}\) weight.

Let G_aniso(e) denote the face-compatible graph minimum
of Σ_j ℓ_j z_jᵀQ_j z_j per period volume. If no high
face winding contributes in direction e, then
$$
      k_\eta(e)/\sqrt\eta\longrightarrow G_{\rm aniso}(e).
                                                                    \tag{2}
$$
The upper error in \(k_\eta(e)\le\sqrt\eta G_{\rm aniso}(e)
+O_e(\eta)\) holds for the fixed tiling and tensors;
the lower result here is a limit, not that same error
rate. The positive-order, square-root-order and η-order
winding classification still holds. This follows
from (2) or for the scale count by comparison with the
scalar coefficients using the fixed ellipticity
constants. The matrices in (1) are the same positive
cycle-to-complete-graph construction as before, with
new masses and gap weights.

## 2. Local lower fields: the axial component disappears weakly

Fix the interior of one edge, restrict to a fixed trimmed
axial interval I, and use a constant-radius transverse
cylinder of radius R. Write \(\epsilon=\sqrt\eta\),
\(\tau=\log(R/r)\), and \(\xi=\epsilon\tau\).
Let U(t,ξ,θ) denote the test field in these coordinates.
In the energy divided by ε, the gradient vectors in
the rotating (r,θ,t) frame are exactly
$$
 \begin{array}{ll}
 \mathrm{high}: & (-U_\xi,\;\epsilon^{-1}U_\theta,\;
                                      (r/\epsilon)U_t),\\
 \mathrm{low}:  & (-\epsilon U_\xi,\;U_\theta,\;r U_t),
 \end{array}
 \qquad r=R\exp(-\xi/\epsilon),                                    \tag{3}
$$
integrated against the original H_c or B_c tensors,
respectively, in dξ dθ dt. This is a direct polar
change of variables; the negative sign comes from
inward log radius. The rotating tensors are uniformly
elliptic, since the given tensors are fixed.

Consider fields with energy O(ε). After locally
subtracting a common, possibly contrast-dependent
reference, high-sector means at the outer radius are
bounded in L²(I). The construction of this reference
and the limiting outer means is given in §4.
On each finite ξ strip, (3) bounds high U_ξ and
ε⁻¹U_θ in L². Weighted averages in each high group
have bounded L²_t H¹_ξ norm. Angular Poincare and its
endpoint trace version show that the high fields
and their angular boundary traces differ from these
means by quantities tending to zero in L² on the
finite strip. The limiting high fields are therefore
\(h_i(t,\xi)\), independent of θ on their respective
groups. In a low gap the angular derivative is bounded
in L² by (3), and the adjacent high trace supplies a
bounded endpoint value. This bounds the low fields
in L² and permits weak limits in the angular H¹
space. Their endpoint traces are the corresponding
h_i and h_(i+1).

For any compact subinterval of ξ>0, the last
components of both (3) converge weakly to zero.
They are already L² bounded. In distributions
integrate with respect to t against a compactly
supported test function. The factors r/ε and r are
independent of t and tend uniformly to zero there
by exponential decay, while the fields are L² bounded.
Likewise \(\epsilon U_\xi\) in a low gap converges
weakly to zero by integration in ξ. This argument
allows rapidly varying axial gradients; it explains
why a pointwise minimization over an axial derivative
would give an incorrect Schur complement. The fact
that the outer radius is constant in this lower
cylinder is used in the integration in t.

Use weak lower semicontinuity on compact ξ strips
and then exhaust ξ>0. In a high sector the remaining
weak components are \((-h_i',q,0)\), where q is some
weak limit of the scaled angular gradient. Minimizing
the quadratic expression in q gives the radial
coefficient \(H_{rr}-H_{r\theta}^2/H_{\theta\theta}\).
In the low sectors the only remaining component is
the angular derivative. With the identified endpoints,
weighted Cauchy–Schwarz yields \(b_i|h_{i+1}-h_i|^2\).
Thus the limiting lower energy in the cylinder,
divided by ε, dominates
$$
  \int_I\int_0^\infty \bigl(h_\xi^\top M h_\xi+h^\top L h\bigr)
          \,d\xi\,dt.                                            \tag{4}
$$
The h trace at ξ=0 is retained by weak H¹_ξ
compactness, even though the axial argument used
only ξ away from zero. For each t diagonalize
\(M^{-1/2}LM^{-1/2}\) and use the scalar half-line
minimum, or first use a finite strip with free endpoint
and send its length to infinity. The minimum of (4)
is the boundary quadratic given by (1).

## 3. Local upper fields: a necessary angular corrector

For outer high values z choose
$$
 h(\xi)=M^{-1/2}\exp[-\xi (M^{-1/2}LM^{-1/2})^{1/2}]M^{1/2}z .
$$
On each high group let g_i be a continuous angular
primitive of \(H_{r\theta}/H_{\theta\theta}\), with
any fixed mean normalization. It is integrated
through the internal high interfaces of the group,
so is continuous across them. The upper field is
$$
 U=h_i(\epsilon\tau)+\epsilon\chi(\tau)h_i'(\epsilon\tau)g_i(\theta)
 \quad\text{on high sectors},
$$
where χ=0 at τ=0 and χ=1 for τ≥1, with a bounded
derivative. In low gaps interpolate the adjacent
actual traces using the one-dimensional
\(B_{\theta\theta}^{-1}\) coordinate. Traces agree,
and the common constant component has no derivative.

Away from the outer cutoff the scaled high angular
gradient is \(h_i' H_{r\theta}/H_{\theta\theta}\), so
the square completion in the high quadratic has
exactly the claimed in-plane radial coefficient to
leading order. Terms from the cutoff have energy
O(ε²) on its bounded log interval; the remaining
correction derivatives and radial low-gradient terms
give O(η) error by the exponential mode bounds.
The low angular traces differ from h_i by O(ε)
times a decaying mode, so their leading angular
energy is exactly the stiffness in (1), with
O(η) correction. These estimates hold also for
piecewise constant grain tensors: only continuity
of the primitives and interpolation at sector
boundaries is needed.

For the tapered global tube, differentiating the
log coordinate axially contributes \(R'(t)/R(t)\)
times U_τ; the physical axial component in the log
energy is \(R'(t)e^{-\tau}U_\tau\). On high groups
both log transverse derivatives are O(ε), so the
cross terms with the axial component have energy
O(ε²) by the exponential radial weight. On low
groups the angular derivative is O(1) and U_τ
is O(ε); the axial cross contribution is even
smaller after the factor η. The axial square costs
the usual O(η) or less. The fixed angle constants
may depend on the grain ellipticity and tiling.

At the outer wall χ=0 and the high data are the
original constants. The new low gap interpolation
is still Lipschitz in angle, so the vertex sphere
and exterior extension of the scalar polyhedral
argument applies without change. Outside the tubes
only the low phase pays energy. This proves the
upper half of (2), including its O(η) correction.

## 4. Finish the global lower bound

For a fixed no-face-winding direction the upper
field gives total energy O(ε). Alternatively use
uniform ellipticity and the scalar comparison to
see that scale. Work with affine-periodic smooth
approximants to the infimum. The unweighted high
gradient energy is O(ε). Fixed high cell averages,
their face-patch trace comparisons, and a lifted
face forest provide a face-compatible graph
assignment. On each fixed trimmed cylinder the
outer high-arc mean error from its assigned z_j
is O(√ε) in L²_t by the fixed-radius trace estimate.
One may use any fixed positive bounded angular
weight for those means; the weak limiting high
fields are angular constants.

The assignments can be normalized independently per
connected edge-graph component, keeping all affine
jumps. Their differences across active edges are
bounded: scalar uniform ellipticity and the scalar
transverse lower bound imply a bounded squared
outer contact-mean difference after division of
the total energy by ε, and the high trace comparison
transfers that bound to the assigned values.
Finitely many lifted contact links then bound
the graph potentials in this component gauge.
Subtract the same gauge constant on each cylinder.
We obtain bounded outer means, as required for §2,
and a subsequential limiting affine-periodic
face-compatible graph assignment. The gauge
changes neither any contact differences nor the
PDE energies used locally.

Apply (4) on the disjoint trimmed cylinders. Their
interval lengths tend to the full edge lengths
as the geometric trimming tends to zero; one
may use the same limiting graph assignment because
the cell averages and face forest do not depend on
this trimming. Adding the lower quadratic contact
terms gives at least the graph minimum.
Combined with the upper recovery this proves (2).
The positivity and kernel descriptions are the
same as in the scalar problem. In particular a
nominal high vertex contact alone creates no
square-root coefficient, even for oblique grain
principal axes. A contributing high face retains
a positive lower scale by ellipticity and its
lifted winding trace.

## 5. Cubic checkerboard: explicit off-diagonal coefficients

For a right planar quadrant with transverse matrix
\(\left(\begin{smallmatrix}a&c\\c&b\end{smallmatrix}\right)\)
let d=√(ab−c²). Its reciprocal angular integral
in the positive-positive quadrant is
$$
 \int_0^{\pi/2}\frac{d\theta}
   {a\sin^2\theta-2c\sin\theta\cos\theta+b\cos^2\theta}
    =\frac{\pi/2+\arctan(c/d)}{d},
$$
by u=tan θ and completing the square. The
opposite quadrant has the same value; the alternate
quadrants negate c. Thus in an orthotropic
aligned grain (c=0) the effective radial mass
is (π/2)√(ab), and the reciprocal gap coefficient
is √(ab)/(π/2). The geometric, not the arithmetic,
transverse mean is relevant.

In the regular cubic checkerboard with fixed
high H and low B throughout their phases, let
t be the edge axis, i,j the transverse coordinates,
and let a_t,b_t be the square roots of the determinants
of the respective transverse blocks. Define
$$
 w_t^\pm=\sqrt{
 a_t b_t\,\frac{\pi/2\pm\arctan(H_{ij}/a_t)}
                    {\pi/2\mp\arctan(B_{ij}/b_t)}} .
$$
These are the two-terminal weights for the two
diagonal contact signs. Opposite physical links at
each high node have equal weights, so the affine
graph assignment is stationary. Counting the four
diagonal directions in each transverse plane,
the exact leading quadratic form is
$$
 G_{\rm aniso}(e)=
  \frac12\sum_t\left[
   w_t^+(e_i+e_j)^2+w_t^-(e_i-e_j)^2
  \right].
$$
For diagonal H and B this gives diagonal coefficients:
the three contact weights are the fourth roots
of the products of the two transverse entries
from each phase. For an oblique example choose
\(H=\left(\begin{smallmatrix}1&1&0\\1&2&0\\0&0&1\end{smallmatrix}\right)\)
and B=I. Then
\((G_{\rm aniso})_{xy}=(\sqrt6-\sqrt2)/4\).
An off-diagonal macroscopic tensor term is present
despite the unrotated cubic cells. The result
reduces to \(2\sqrt{ab}\,I\) for H=aI and B=bI,
the regular scalar checkerboard law.

## Reproduction and related context

The [symbolic checker](anisotropic_contacts_check.py)
verifies the angular integral, the role of the
transverse block, and the lifted stationarity and
tensor of representative checkerboards in periods
two and four. The
[fixed transcript](anisotropic-contacts-check.txt)
can be reproduced with Python and SymPy:

~~~sh
set -o pipefail
python3 -B anisotropic_contacts_check.py | cmp - anisotropic-contacts-check.txt
~~~

General anisotropic planar dualities and checkerboard
corner analyses have significant precedent; see
[Milton's account of planar duality](https://doi.org/10.1137/1.9781611977486.ch3)
and [Borcea and Papanicolaou on high-contrast networks](https://doi.org/10.1137/S0036139996301891).
Here the coefficient comes from an edge strip in a
three-dimensional continuum with anisotropic grains.
Angular weak limits, not a planar reciprocal identity,
justify the transverse block even with axial cross
terms. The proof gives no uniform assertion when the
grain tensors themselves degenerate with η, or when
geometry and contrast jointly change. The checker is
not a numerical continuum solver or a material test.
