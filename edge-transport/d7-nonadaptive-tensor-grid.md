# A matching fixed-grid bound for the noisy D7 registration problem

Research draft. For the
[specially spaced nominal thick seven-deck templates](https://github.com/SHIN09-git/microstructure-transport-limits/blob/0458a9798e44336446f065bbc62a0bd35a823b7a/edge-transport/d7-adaptive-registration.md),
take \(R=\sqrt r\), a known orientation, and an arbitrary unknown
translation. There is a deterministic *nonadaptive measurement design*
using \(O(r^{-1})\) positions, which identifies the specimen exactly
with noiseless labels. With independent fresh bit flips of rate
\(p<1/2\) at each read and a known lower bound on
\(g=1-2p\), the same design with preallocated repeated reads
achieves error at most \(\alpha\) uniformly with
\[
O\left(\frac{\log(2/\alpha)}{r g^{2}}\right)
\]
total reports (substitute the known lower bound for \(g\)).
For \(p\ge1/4,\ 0<\alpha\le1/4\), a matching lower bound
holds for any nonadaptive design under the uniform unknown
translation experiment with the two type-I/II guarantees.
This makes the \(\sqrt r\)-versus-\(r\) budget gap with the
[noisy sequential adaptive result](https://github.com/SHIN09-git/microstructure-transport-limits/blob/8ff77741fe13baf6de6f158e16ce3e7e724d344d/edge-transport/d7-adaptive-sequential.md)
sharp in its stated regime. This is an ideal two-template result,
not broader sensor calibration or robustness to spatially correlated
or persistent errors.

## Common stripes by fixed tensor-grid line averages

Take a full Cartesian grid on the unit torus: y and z mesh at most
\(\epsilon R\) for fixed small \(\epsilon>0\), and x mesh a
small **fixed** constant \(h_x>0\). Require \(h_x\) smaller
than a fixed fraction of the shortest active gate plateau, as well
as the fixed merge-support separations. All scales allowed to affect
\(h_x\) are fixed aspects of the known template architecture, not the
vanishing r or R. There are \(O(R^{-2})=O(r^{-1})\) grid positions.
For every fixed x,z grid pair, consider its whole y line:
if the isolated horizontal merge stripe label is high, all
true labels on that line are high, since the smooth maximum in
the chosen geometry dominates the horizontal score.
Otherwise a high label requires y to lie inside one of the
finite ordinary or guard y bands that activate another score.
The widths of those bands are \(O(R)\), including their
clipped score collars; outside them both other classes are
inactive and the isolated horizontal sign is returned
(exactly near its zero by isolation, and negative away from
the zero). The high fraction among the uniformly spaced y
samples on such a line is at most \(C R\), uniformly over
translations: each band occupies at most its length times
the grid density plus two points. Thus the majority sign of
a y line identifies the horizontal stripe exactly for small
enough \(R\); the mirrored z line identifies the vertical stripe.
This argument uses more positions than the two-probe AND, but
all measurements are now planned before any report arrives.

In noiseless data obtain the same horizontal and vertical
stripe grids by these two line averages. The common stripe
geometries locate the ordinary z-band midpoint to \(O(\epsilon R)\)
as before; a coarse x run at the recovered z center gives the
axial merge midpoint to \(O(h_x)\). The fixed x mesh
necessarily hits a flat part of the merge stadium, and an
ordinary stripe is distinguished from narrower guard strips by
a run of width at least \(R\). At this recovered x merge midpoint,
the vertical ordinary widths are in their common plateau
for \(h_x\) small, so their ordinary centers and unique periodic
spacing signature estimate the fractional y shift to \(O(\epsilon R)\).
The exact x precision in the earlier bisection proof was more
than needed for this purpose: a fixed-size plateau at each gate
only needs a fixed axial accuracy. Thus a nearest **already
queried** x grid point can realize a test at the intended gate
plateau, and nearest y,z mesh points can realize a test at its
mutable annulus of nominal radius \(R/2\), without falling into
the inner radius \(r\) or outer radius \(R\). Taking \(h_x,\epsilon\)
small enough establishes these transverse and axial margins
uniformly. A fixed finite list of eight gate readings per
original row in one addressed macrocell then determines whether
one all-strong row exists. This decoding is data-dependent but
the measurement design is not.

## Independent errors and data-dependent indexing

Before seeing any labels, reserve two independent blocks of repeated
reports at every grid position. In the first block use each
line's mean of the raw binary reports and threshold it at \(1/2\).
If the isolated stripe is high this mean has expectation
\(1-p\). Otherwise its expectation is at most
\(p+g C R\). For sufficiently small \(R\), both differ from
the threshold by at least \(g/4\). The reports on one line are
independent even though the true labels can vary; Hoeffding
therefore gives wrong-stripe probability at most
\(2\exp[-c (M/R)g^2]\) with \(M\) repeats at each point.
There are only \(O(R^{-1})\) horizontal and vertical
(x,transverse) line estimates because the x-grid size is fixed.
Correlations between different averages do not affect a union
bound. Choose \(M=C g^{-2}\log(2/\alpha)\). Then for all
small \(R\) the union bound is at most \(\alpha/2\):
\(1/R\) dominates \(\log(1/R)\), and constants can cover
the fixed small-scale interval. On the good event, decode
the noiseless stripe grids as just proved.

Use only the second, independent block for the finite set of
gate positions selected by that decoding. The set is measurable
from the first block, so its raw reports in the second block
remain independent with their original flip rates, even
after conditioning on every first-block observation.
Use \(M'=C'g^{-2}\log(2/\alpha)\) reports there (allocated
ahead of time to **every** grid location), with constants
absorbing the fixed number of selected gates.
Hoeffding and a union bound yield at most another
\(\alpha/2\) error. Measured cost includes the whole second
block, not only the adaptively indexed subset, and is
\(O(R^{-2}g^{-2}\log(2/\alpha))\) as stated.

## Matching lower bound in the high-noise regime

The preregistered symmetric difference is \(\Delta=O(r)\)
for the nominal pair; all changed tube portions have transverse
area \(O(R^2)\) across a fixed finite list of windows.
Reveal both the common random seed of a proposed nonadaptive
plan and the uniform translation in its statistical experiment.
This can only help a classifier. Conditional on these data,
the plan's locations are fixed, and paired Bernoulli channels
supply zero KL wherever the two true labels agree. Where they
differ a fresh read supplies
\(g\log((1-p)/p)\le Cg^2\) for \(p\ge1/4\).
The probability of disagreement at each fixed offset under
the common uniform translation is \(\Delta\). Additivity and
averaging yield KL at most \(Cng^2r\), also after dropping
the auxiliary seed and translation. A binary decision with
both type-error probabilities at most \(\alpha\le1/4\)
has KL at least
\((1-2\alpha)\log((1-\alpha)/\alpha)\ge c\log(1/\alpha)\),
by the binary data-processing inequality and its monotonicity
on the given probability ranges. Thus
\(\Omega(r^{-1}g^{-2}\log(1/\alpha))\) reports are necessary.
For noiseless labels and any fixed Bayes advantage, the
same rate in \(r\) follows by the elementary common-translation
union coupling \( {\rm TV}\le n\Delta\). The results compare
the two sampling strategies in the stated promise problem
and do not charge external PDE solving costs.
