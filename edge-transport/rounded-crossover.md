# Three-parameter sparse crossover: size, contrast and edge radius

Research draft, not peer reviewed. This combines
[vanishing-excess sparse carriers](vanishing-excess.md)
and the [cubic rounded-edge law](rounding.md). It concerns
a specified continuum geometry near a lattice edge, not
a thermomechanical model of defects.

## Result and regimes

Start from any rank-three 18-neighbour high voxel mask
of period L with n=n_*(L)+K high sites and J=K+1=o(L).
On every original alternating lattice edge use the same
radius fraction λ and the same edit: all inner cores
are low (gaps) or all inner cores are high (bridges),
with tapered radius R(t)=κ min(t,1−t), κ=1/8.
Let T=log(1/λ), ε=√η. An unchanged core has λ=0, T=∞.
Additionally one may lower the coefficient between η and
1 anywhere in a **central ball of fixed radius 1/16 in
any original high cube**, independently for each cube.
This does not include changes reaching the outer
faces or edge neighbourhoods. It allows small spherical
low cavities, among other inclusions.

In the joint regime L/J→∞, η→0 and T→∞, without a
relative rate restriction, put
$$
  w=\epsilon\tanh((4/\pi)\epsilon T)\quad\text{in a gap},\qquad
  w=\epsilon\coth((4/\pi)\epsilon T)\quad\text{in a bridge}.
$$
With the body-diagonal s and Q_s=(4/5)I+(2/5)ssᵀ of the
sparse carrier, the continuum tensor satisfies
$$
 \mathcal K_{L,\eta,\lambda} =
   \eta I+\frac{w}{L^2}Q_s+
   O\!\left(\frac{\eta}{\log(L/J)}
       +\frac{w}{L^2}\left[\frac JL+\epsilon+\frac1T\right]\right).
                                                                    \tag{1}
$$
The operator-norm constants are uniform over the stated
near-minimum masks and central inclusions. A bounded
spread of radii in logarithmic coordinates T_j=T+O(1),
with the same edit, gives (1) as well; the constants
can depend on the spread bound. No corresponding
claim is made for arbitrary mixtures of gaps and bridges.

When εT→0, \(w_{\rm gap}\sim(4/\pi)\eta T\) whereas
\(w_{\rm bridge}\sim(\pi/4)T^{-1}\). Relative to the
ambient phase, the sparse correction is governed by
T/L² for short-log gaps and by 1/(η T L²) for short-log
bridges. In fact T=o(L²) guarantees ambient domination
for gaps without any short-log assumption, since
tanh x≤x. A gap radius that shrinks as a power of L
therefore does not preserve the detectable sparse
sharp-contact enhancement. With η=L⁻⁶ and T=L²
the gap tensor divided by η tends to I+(4/π)Q_s,
whereas with η=L⁻³ and T=L the bridge tensor
divided by η tends to I+(π/4)Q_s. If s varies, these
statements compare each cell to its own orientation.

## Lower bound: retain a face-energy pool

Let E_t be the energy in the alternating tapered tubes
and E_h the high remainder energy outside those tubes
and, when inclusions are allowed, outside the central
balls. The [cubic finite Robin analysis](rounding.md)
gives lower and upper tube admittances α_−, α_+.
Uniformly in the stated joint regime,
$$
 \alpha_\pm=w[1+O(\epsilon+1/T)],\qquad
 0<w\le C(\epsilon+1/T).                                         \tag{2}
$$
For example ε/tanh(cεT)=O(ε+1/T) controls both
the gap and bridge Robin ratios. The axial taper
charge of the upper trial is at most
C(α_+²+λ²α_+) times the squared terminal difference
per unit length.

Use high-cell center averages m_i as in the cubic
contact transfer. With a possible central inclusion,
first extend the field into the entire ball r<r₀=1/16
from its pure-high annulus [r₀,2r₀]. In spherical
coordinates about the center put
\(\widetilde U(r,\omega)=U(2r_0-r,\omega)\) in the
inner ball. This matches the trace and has Dirichlet
energy at most that in the annulus: the radial measure r²
is no larger than the corresponding source measure,
and the three-dimensional angular gradient measure is
dr. This argument can first use smooth fields and then
density; the center point contributes no additional
boundary energy. The surrounding annulus is in the
high remainder, and the extension does not affect
the face and tube trace regions. Thus the center averages
of the extended field satisfy the same remainder trace
inequality with a fixed change of constant. No Poincare
estimate on an arbitrarily perforated domain is needed.

Without contracting face components, transfer the
outer tube means to the differences Δm of center
averages. The squared error is at most C E_h before
weighting. In the weighted norm, the triangle inequality
followed by Cauchy–Schwarz gives
$$
 E_t+\tfrac12 E_h
     \ge \frac{\alpha_-}{1+C\alpha_-}
                    \sum_{\text{alternating links}}(\Delta m)^2. \tag{3}
$$
Use the *other* half of E_h to bound below a fixed
constant times the squared high-face differences,
by the usual common face patch estimate. This records
the face energy without a growing-component contraction
constant.

Take the six prescribed paths obtained by extracting
the short core from the mask. A nonalternating
diagonal in a prescribed path can be replaced by
a two-face path through an intermediate high cube
in its plaquette, since the contact is not alternating.
The squared difference is at most twice the sum
of the two squared face differences. Any physical
face is used in at most eight such replacements:
four choices of the perpendicular signed step
for the plaquette, then two candidate diagonals.
With the face itself charged at most once, total
charge is at most 17. For α_- sufficiently small,
the fixed face pool pays all prescribed face and
nonalternating steps at coefficient
α_-/(1+Cα_-). It does not reduce the coefficient
already obtained for alternating steps. The local
energy is therefore bounded below by this coefficient
times the unit-weight minimum along the prescribed
paths, which is L eᵀQ_s e+O(J|e|²) by the lengths
and windings of the short core. Keeping this face
pool is important for bridges, where w can be much
larger than √η.

Add the bulk baseline using the exact periodic identity
$$
 E=\eta L^3|e|^2+\int(a-\eta)|\nabla U|^2+
                          \eta\int|\nabla U-e|^2.
$$
The residual terms are nonnegative and can be
restricted to the disjoint tube and high remainder
regions, of total volume O(L). On the low part a
gradient comparison with slack 1/L loses
O(η L² |e|²) before normalization; on the high
part use at least the fraction 1−η of the full
gradient cost. This is the same no-double-counting
argument as in the [joint crossover](joint-crossover.md).
Together with (2) and (3) it proves the lower half
of (1), including arbitrary stated central inclusions.

## Upper bound and stability in the log radius

Use the face-compatible progress plateau trial
from the vanishing-excess theorem. Its sum of
squared alternating contact differences is at most
L eᵀQ_s e+O(J|e|²), with uniform carrier Lipschitz
control. Its wall data fit the rounded trial with
no change: the high arc traces are constant and
compatible across faces, the low arcs interpolate
them, and the two endpoint constructions give the
same profile throughout each tube. The local trial
pays the α_+ transverse cost and the axial error
quoted above. The logarithmically localized low
exterior and the extra-cluster patches are unchanged,
at cost \(\eta L^3|e|^2+O(\eta L^3|e|^2/\log(L/J))\)
including the ambient gradient. The original high
gradient vanishes outside the tubes. This proves
the upper estimate without central inclusions.
Lowering a coefficient can only lower the minimum,
so the same upper bound applies with them. Now (2)
and λ²≤C/T give (1).

If T_j∈[T−B,T+B], bracket the cores by the two
common radii. Enlarging gaps only lowers all pointwise
coefficients; enlarging bridges only raises them.
Keep central inclusions fixed in the comparison.
The leading w at T±B differs from w at T by
relative O(B/T), from monotonicity and concavity
of tanh and reciprocation for coth. Thus no estimate
on edge-dependent trial profiles is needed for this
bounded-spread conclusion.

## Scope and reproducibility

Logarithmic corner rounding already appears in the
planar analysis of [Balagurov (1980), §3](https://jetp.ras.ru/cgi-bin/dn/e_052_04_0787.pdf).
The result here couples it to a sparse three-dimensional
continuum tensor across three simultaneous limits.
Central inclusions preserve the outer high contacts.
The estimate does not apply to voids that reach the
tube walls, to arbitrary fixed-radius defects, or to
arbitrary rank-three masks without the sparse budget
promise. No finite continuum value or fabrication
experiment is inferred from the power-log examples.

The [checked output](rounded-crossover-check.txt)
diagnoses selected scalar finite admittances and
checks exact bounded face-use on finite prescribed
paths with growing excess. Reproduce with Python,
mpmath and the existing standard-library graph helpers:

~~~sh
set -o pipefail
python3 -B rounded_crossover_check.py | cmp - rounded-crossover-check.txt
~~~

The scalar values are numerical diagnostics, not
rigorous finite-period continuum bounds.
