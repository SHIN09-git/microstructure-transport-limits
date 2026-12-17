# Rounded multi-terminal edges: a matrix transport law

Research draft, not peer reviewed. This extends the
[fixed polyhedral edge law](polyhedral.md) and the
[two-terminal cubic rounding law](rounding.md).
It describes specified edits to phase labels at a tapered
edge, not interfacial resistance or a specific manufacturing process.

## 1. Geometry and the sharp rounded network

Fix the periodic convex face-to-face polyhedral tiling, binary colouring,
period volume and continuum energy in [the polyhedral note](polyhedral.md).
At each active edge j of length ℓ_j, let θ_i be the widths of the
successive high-sector groups and φ_i the widths of their intervening
low angular gaps. As usual merge consecutive high sectors that share
a face. Set
$$
 M=\operatorname{diag}(\theta_i),\quad
 h^\top L h=\sum_i(h_{i+1}-h_i)^2/\phi_i,\quad
 A=M^{-1/2}LM^{-1/2}.
$$
These matrices are edge-specific. Sum the two gaps separately when
there are two groups. Let ω range over the square roots of the
positive eigenvalues of A; the constant mode after multiplying by
M^(1/2) is excluded. Use the same disjoint tapered outer tubes
R_j(t)=κ min(t,ℓ_j−t), choosing κ sufficiently small depending
only on the fixed tiling.

In each tube leave the sectors unchanged for λ_j R_j(t)<r<R_j(t).
Inside r<λ_j R_j(t), replace all sectors by low material (gap) or
by high material (bridge). Write T_j=log(1/λ_j),
ε=√η, using T_j=∞ for an unmodified edge. All T_j and edits
may vary independently, but are constant along each edge.
Define the ideal multiplier on each positive mode by
$$
 w_j(\omega)=\epsilon\omega
    \begin{cases}
        \tanh(\epsilon\omega T_j), &\text{gap},\\
        \coth(\epsilon\omega T_j), &\text{bridge}.
    \end{cases}                                                  \tag{1}
$$
Its constant-mode value is defined to be zero, including in the
bridge case. Reconstruct the local matrix D_j from these multipliers
in the orthonormal eigenbasis of A and congruence by M^(1/2).
Define G_e(D) as the normalized minimum of
Σ_j ℓ_j z_jᵀD_j z_j over affine-periodic graph assignments
compatible with all original high faces, just as in the
[unrounded law](polyhedral.md).

**Theorem.** Suppose e pairs to zero with all original high
face-windings. If some original high edge-or-face winding
pairs nontrivially with e, then as η→0 and every λ_j→0,
at arbitrary relative rates,
$$
       k_{\eta,\lambda}(e)\sim G_e(D).                            \tag{2}
$$
Each D_j is a weighted graph Laplacian on the high terminals.
It is in general not the sharp unrounded Laplacian multiplied
by a common scalar. If there is no contributing face-or-edge
winding, k remains of order η in a fixed nonzero direction.
If a face winding contributes, k is bounded above and below
by strictly positive constants in the edited model. For
unmodified tubes the quantitative estimate below also sharpens
the unrounded expansion to error O(η) for a fixed polyhedral tiling.

## 2. Finite-radius modal inequalities

For one edge set τ=log(R/r). Let h(τ) be the vector of angular
means of U on the nominal high sectors. In the annulus the radial
Jensen bound and the low-gap jump inequality of the original law
give the lower functional with mass M and stiffness
ηL/(1+Cη). Here and below constants C may depend on the fixed
angles. For the upper trial take U constant at h_i on each
high arc and linear in angle through each low gap. Its angular
energy is exactly η hᵀLh and its radial mass is bounded above
by (1+Cη)M, by the elementary integral of the square of a linear
interpolant. Use a common sufficiently large C for both bounds.

Put b=η in a gap and b=1 in a bridge. The homogeneous disk
adds a terminal energy bounded below by
b Σ_i θ_i(h_i(T)−\bar h_M)^2. Indeed, for any trace f on its
circle the disk energy divided by b is at least the circle
L² norm squared of f minus its global mean. This follows from
the circle Fourier modes (their radial harmonic powers have
energies |n| times their boundary norms squared), or from
angular Poincare on the radial log half-line. By Jensen, the
circle norm is at least the sum of squared arc means minus
that same constant, weighted by θ_i; minimizing over constants
can only lower this to the stated expression. The upper
interpolant achieves at most C_b b times that expression, with
C_b depending only on the angles: on the inner disk take its
nonconstant angular interpolant times r/(λR), leaving \bar h_M
unchanged. Its energy is b/2 times the sum of the circle
norms squared of that interpolant and its angular derivative.
This gives the claimed angle-dependent bound. The constant
mode has zero boundary cost.

In the eigenbasis of A on M^(1/2)h the two annular bounds
therefore reduce to scalar Robin problems. For a positive mode put
$$
\begin{split}
 p&=\epsilon\omega/\sqrt{1+C\eta},\\
 \mu_-&=\epsilon\omega/\sqrt{1+C\eta},\qquad
 \mu_+=\epsilon\omega\sqrt{1+C\eta},\\
 \beta_-&=b,\qquad \beta_+=C_b b.
\end{split}
$$
Their minimum cost per squared outer amplitude is
$$
 \alpha_\pm =
   \mu_\pm\frac{\beta_\pm+\mu_\pm\tanh(pT)}
                  {\mu_\pm+\beta_\pm\tanh(pT)}.                  \tag{3}
$$
For the artificial upper functional the mass on this mode
is 1+Cη; for the lower it is 1. Their respective products
of mass and p are μ_+ and μ_−. The elementary minimizer is,
writing μ,β for either choice,
$$
 F(\tau)=
 \frac{\cosh(p(T-\tau))+(\beta/\mu)\sinh(p(T-\tau))}
      {\cosh(pT)+(\beta/\mu)\sinh(pT)} .
$$
It has F(0)=1, satisfies F''=p²F and the natural Robin condition
at T; integration by parts gives α=−mass F'(0). At T=0
the disk alone has cost β in the bound, and at T=∞ the
coefficient is μ with the exponential trial. Set the constant
mode to zero in both bounds. Denote the reconstructed
matrices by D_− and D_+.

The axial contribution of each trial mode is bounded by
C(α_+²+λ²α_+) times its squared outer amplitude, per unit
length. In the annulus F is positive, decreasing and
convex, hence |F'|≤α_+/(1+Cη). Differentiating τ when R(t)
varies gives R'/R, while radial area supplies R²e^(−2τ).
In the core the same axial weight is at most λ²; the
unweighted radial part of its transverse energy is at
most the terminal energy already charged. The finite
bound on R' and the elementary radial integration give
the asserted estimate. Traces agree at the inner boundary.

For a gap, β/μ=O(ε), and for a bridge β/μ has order 1/ε.
Since tanh x≥x/(1+x) for x≥0,
ε/tanh(pT)=O(ε+1/T) along the simultaneous limit.
In (3) factor out μ tanh(pT) for a gap, or μ coth(pT)
for a bridge; the residual multiplier in both cases tends
to one. Rescaling pT to εωT is a relative 1+O(η) in
either hyperbolic function, by monotonicity and concavity
of tanh and taking reciprocals. Thus every positive α_±
is asymptotic to (1), tends to zero, and has ratio to η
tending to infinity. There are finitely many positive
modes. The matrix estimates are relative quadratic
inequalities, even if different edges or modes have very
different magnitudes.

### Why these are genuine network Laplacians

In original terminal values the strip energy has diagonal
positive radial masses and nonnegative angular pair conductances.
The Robin endpoint penalty is also a nonnegative pair
energy: Σ θ_i(h_i−\bar h_M)^2 equals
Σ_(i<j) θ_i θ_j(h_i−h_j)^2/Σ θ_i.
The same argument below works with no endpoint penalty
(free end) or with the hard constraint of all equal end values.
These respectively give the tanh and coth symbols in (1).
For a unit coordinate outer value, taking positive parts
of all strip profiles cannot increase the energy: gradient
and pair differences contract, and the hard equal-value
constraint, if present, is preserved. Strict convexity
on the space of zero-outer-boundary corrections implies
that the minimizer was nonnegative. Its initially zero
components have right derivatives ≥0. The outward boundary
current of each such terminal is minus its derivative
times its mass, so the off-diagonal entries of the associated
matrix are nonpositive. Constant data cost zero, giving
zero row sums. This proves the Laplacian property both for
the finite bounds and for (1). It is not based on entrywise
evaluation of tanh or coth on a matrix.

## 3. Unmodified high remnants for the lower bound

For the exterior upper construction the same vertex sphere
and tube walls as in the polyhedral proof apply: all wall data
are constant on high arcs and interpolate low arcs, unchanged
by the inner edit. A lower trace argument, however, must
not apply the convex-cell Poincare inequality to a high cell
whose edge may have been removed. We use two fixed remnants
that avoid the edits. This also yields a full-length trace
bound without trimming the edge endpoints.

For each high cell C_i retain a small closed ball B_i of
positive volume in its interior. Let D_i be the part outside
the original outer tubes of radius R (removing tubes at all
incident edges causes no harm) and D'_i the part outside
tubes of radius B R, for a fixed sufficiently large B.
Choose κ so that all the larger 2B R tubes fit the sector
geometry and are disjoint. At an edge axis project onto its
transverse plane and let u_x be the transverse vector of
x∈C_i. The vectors u_x belong to the closed planar wedge
formed by the incident supporting faces. For y∈B_i its
transverse vector lies strictly inside that wedge and has
uniformly positive length. In particular there is a uniform
c>0 over finitely many cell–edge incidences with
$$
 |(1-s)u_x+s u_y|\ \ge\
       c\bigl((1-s)|u_x|+s|u_y|\bigr),\qquad 0\le s\le1 .
$$
Indeed a unit u_x cannot approach the negative of any
unit u_y; use the angle bisector of their two directions.
A supporting half-plane suffices at a flat subdivided
face, since B_i is strictly inside it. Take B≥1/c.
For x outside the enlargement, c|u_x|≥κ min(t_x,ℓ−t_x);
if the projected axial coordinate t_x lies outside the
edge this is automatic. At y choose κ small enough that
c|u_y| dominates κ times either affine expression t_y
or ℓ−t_y whenever positive. Use along [x,y] the same
branch of min that was active at x as an affine upper bound
on min. The preceding inequality shows that the segment
does not meet the original outer tube. This holds for each
edge. Thus for every x∈D'_i and y∈B_i the segment lies in D_i.

Write m_i=avg_(B_i)U. Jensen along the segments and average
over x,y. In the first half of the segment, changing the
x endpoint has Jacobian bounded below by 1/8; in the second
half change the y endpoint. Both images are in D_i. It follows
that ∫_(D'_i)|U−m_i|² ≤ C ∫_(D_i)|∇U|². Near any vertex
D'_i is exactly radial over a fixed solid-angle set. A
radial cutoff and the one-dimensional Hardy inequality
∫ |h|² dr ≤ 4 ∫ r²|h'|² dr on rays then also give
$$
 \int_{D'_i}\frac{|U-m_i|^2}{\operatorname{dist}(x,\mathcal V)^2}
             \le C \int_{D_i}|\nabla U|^2.                       \tag{4}
$$
Here the distance is to the set of cell vertices; use the unweighted
estimate for the cutoff derivative and for the part away
from vertices. These arguments concern fixed outside
remnants, whose coefficient is exactly one. A fixed central
face patch with a collar in D'_i gives the estimate for
neighbouring cell means by the usual one-dimensional
normal trace and (4).

For a high sector at an edge, compare its values at r=R(t)
to those at radii in [B R(t),2B R(t)] by the radial trace
bound with logarithmic factor log(2B). That latter annulus
lies in D'_i, and the connecting radial interval lies in
D_i. Averaging the outer values with radial area weight
costs R(t)⁻² times the corresponding squared-volume
error. On the annulus this is bounded by a fixed multiple
of dist to the nearer edge endpoint to power −2. Equation
(4) therefore bounds the full-length squared trace error.
The gradient energy along the radial comparison also lies
outside the edited tubes. By a finite face forest with
period shifts choose face-compatible z values from those
cell means. Their differences from the actual outer-arc
means h_j are controlled by the same high-remnant energy:
$$
 \sum_j\int_0^{\ell_j}|h_j(t)-z_j|^2dt
          \le C\sum_i\int_{D_i}|\nabla U|^2.                      \tag{5}
$$
There is no high-face winding obstruction in the assumed
direction. All uses of a remnant gradient in (5) are
disjoint from the transverse contact energies.

## 4. Assemble the sharp graph limit

Write a_± for the largest positive α_± among the active edges,
and λ_max for the maximum of λ_j. Then for a fixed tiling
and direction as in (2),
$$
 \frac{G_e(D_-)}{1+C a_-}
       \le k_{\eta,\lambda}(e)
       \le (1+C(a_++\lambda_{\max}^2))G_e(D_+)+C_e\eta .          \tag{6}
$$
For the lower inequality apply (5) in the weighted norm
given by D_−, so its squared error is at most C a_− E_rem,
where E_rem is the high remnant energy. The transverse
energy is at least the squared norm of h_j. The triangle
inequality and scalar Cauchy–Schwarz combine that tube
energy and the disjoint E_rem, yielding the denominator.
Enlargements are fixed; (6) does not require finite
contrast regularity at the altered interfaces.

For the upper inequality choose the face-compatible
graph minimizer and patch in the explicit tube profiles
as in the polyhedral proof. The exterior low construction
has cost O_e(η), and the high part outside the tubes is
constant on each cell. The axial costs above give the
factor 1+C(a_++λ_max²). The exterior bound is independent
of conductance ratios. After face contraction the energy
is a sum of terms w_ab(x_b−x_a+d_ab)^2 with w_ab≥0
and fixed affine shifts d_ab. A minimizing potential
cannot have a gap between consecutive sorted values in
a connected component greater than max |d_ab|: summing
the stationary currents across that cut would give
nonzero net current of one sign. In a gauge with one
value zero per component this bounds all finite graph
values independently of weight ratios.

Now D_±=(1+o(1))D in relative quadratic form. Its smallest
positive multiplier divided by η diverges among the finite
active edges. If a winding contributes, the fixed sharp
edge network minimum is strictly positive, so
G_e(D) is ≫η. Equation (6) proves (2). If no such winding
contributes, use a graph assignment constant across every
edge's high groups as well as across faces: every tube
trial is constant and the exterior costs O(η). The lower
bound η|e|² gives the claimed order. For a contributing
face winding the high remnant face-mean trace along a
lifted winding path bounds the energy below by a positive
constant, uniformly over the core edits; the affine field
bounds it above. For unmodified tubes α_±=εω(1+O(η))
and λ_max=0, so (6) gives the O(η) error claimed in §1.

## 5. The two short-log limits select different graphs

When εT→0, the gap matrix in (1) is asymptotic to η T L,
retaining only the angular cycle links to first order.
The bridge matrix is asymptotic to
$$
 T^{-1}\left(M-\frac{M\boldsymbol1\boldsymbol1^\top M}
                        {\boldsymbol1^\top M\boldsymbol1}\right),
$$
the complete graph with weights θ_i θ_j/(T Σ θ). For
εT→∞ both recover the original square-root matrix, and
for finite positive εT the modes have different factors.

For four equal high and low sectors of width s=π/4,
put x=εT/s. In units of ε the two distinct positive
spectral weights are u=g(√2), v=g(2) where
g(y)=y tanh(xy) or y coth(xy). The angular-neighbour weight
is v/4 and the opposite weight u/2−v/4. Their ratio
is 2u/v−1. It increases from 0 to √2−1 for a gap, and
decreases from 1 to √2−1 for a bridge. This follows by
differentiating log tanh(ax) and using that t/sinh t
decreases for t>0. The expansions near zero are
(2/3)x²+O(x⁴) and 1−(4/3)x²+O(x⁴), respectively.
Thus omission of the opposite links is leading-order
valid for a short-log gap in this geometry, but not for
a short-log bridge or a sharp contact.

For the earlier [period-two prism](polyhedral.md), edit
all active edges in the same way and use common T.
In the short-log gap limit, divide by (4/π)η T: the
two-terminal contacts have unit weight per length, the
four-terminal angular-neighbour weights are one and
the opposite weights vanish. The exact in-plane
coefficient is (20+9√2)/17. For bridges divide by
π/(4T): the two-terminal weight remains one per length
and all six four-terminal weights are 1/4. The exact
in-plane coefficient is −1/4+9√2/8. If one incorrectly
omits opposite contributions, it becomes
−133/68+36√2/17, an underestimate greater than 22%.
The vertical coefficient under each stated normalization
is 2+√2. The rank and affine jumps are those of the
3D prism, not of a planar reciprocal identity.

Reproduce the [symbolic and exact graph controls](rounded-multiterminal-check.txt)
with Python and SymPy (1.14 tested):

~~~sh
set -o pipefail
python3 -B rounded_multiterminal.py | cmp - rounded-multiterminal-check.txt
~~~

The check verifies the finite Robin expression and
four-mode formula by symbolic identities and tests the
prism through exact stationarity in Q(√2). The continuum
argument is the strip, remnant and patching proof above.
Related logarithmic corner rounding is classical, e.g.
[Balagurov (1980), §3](https://jetp.ras.ru/cgi-bin/dn/e_052_04_0787.pdf).
The present construction treats a specified multi-terminal
three-dimensional edge geometry without claiming priority
for logarithmic resistances, spectral graph functions or
capacity methods.
