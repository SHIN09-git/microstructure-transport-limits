# A conductivity leakage threshold for the connected coded seven-deck pairs

Research draft. For the [independently selectable coded gate geometry](https://github.com/SHIN09-git/microstructure-transport-limits/blob/6e1bcc9c0a82872ca7105a470e400af6061ac1c0/edge-transport/crt-independent-gate-edits.md),
fix the finite architecture, support spacing and all gate profiles
as described there. Choose \(R=\sqrt r\) at small \(r\) and
constituent conductivities \(1,\eta\), \(0<\eta\le1\).
Uniformly over all permitted discrete choices,
\[
K_{A,xx}\asymp r+\eta,\qquad
K_{B,xx}\asymp r^{3/2}+\eta,\qquad
K_{A,xx}/K_{B,xx}\asymp (r+\eta)/(r^{3/2}+\eta).
\]
The same transport bounds hold even after further arbitrary
independent small signed-band perturbations if they preserve the
two enclosing erosions/dilations; for those larger sets of edits
we do not assert exact D7, cuts or topology. Constants depend
on the fixed geometry list. This is an order estimate for the
x direction, not a universal high-contrast law or manufacturing
test.

## Uniform lower bounds in the two arms

The local conductivity everywhere is at least \(\eta\), so
the standard variational lower bound is \(K_{S,xx}\ge \eta\).
For A the published divergence-free path flux has mean \(e_x\)
and energy bounded by \(C(1/r+1/R^2)\) in the high core.
This field can be chosen inside an erosion by \(\zeta r\).
Consequently \(K_{A,xx}\ge c r\) when \(R=\sqrt r\).
No restriction on \(\eta\) is needed for either lower bound.

For B select one common x-directed guard tube of transverse
minor half-width \(r\) and major half-width \(\bar R(x)\);
it is well inside the high phase even after the allowed erosion.
Choose the nominal envelope at each common seam comparable to
\(\min\{R,r+|x-x_s|\}\), with bounded slope and rounded tip at
scale \(r\), and \(\bar R=R\) away from these fixed finite flares.
The stadium contains rectangles with half-widths
\(c r,c\bar R(x)\). Smaller interior rectangles have distance
at least \(c' r\) to the boundary (bounded wall tilt).
Carry a fixed even compactly supported unit reference flux with
the transverse Piola map
\((u,v)\mapsto(y_g+c r u,z_j+c\bar R(x)v)\).
It is periodic and solenoidal, with constant x flux one and
zero transverse mean. Its squared energy in the protected core
is at most
\[
\frac C r\int\frac{1+|\bar R'|^2}{\bar R(x)}\,dx
\le \frac{C'}r\left(\frac1R+\log(R/r)\right).
\]
Here the only logarithms come from the fixed number of seam
flares. At \(R=\sqrt r\) this is \(\le C''/(r R)\)
for all sufficiently small \(r\). Hence \(K_{B,xx}\ge c r^{3/2}\).
Taking maxima of the two lower estimates gives the sums up to
fixed factors.

## Upper bounds

For A place the entire affine-periodic voltage rise in one
fixed positive-length x interval outside the merging layers.
At every cross section within that interval the finite collection
of ordinary tubes and guards has area \(O(R^2)\), still so
under enlargement by \(\zeta r\) using bounded slopes.
The trial gradient is bounded by a fixed constant; its
high energy is \(O(R^2)\) and low energy \(O(\eta)\).
At \(R=\sqrt r\) this proves \(K_{A,xx}\le C(r+\eta)\);
it avoids a short-seam trial that would cost \(\eta/r\).

For B use the published rowwise weak-slot voltage rise, giving
the added coded rows their protected narrow interval,
constant plateaus through all mergers, and the common
background rise in the guards. The transverse cutoffs are
fixed within the positive separation between this architecture's
rows and guard coordinates, uniformly for small \(R\).
Then the gradient in low has an upper bound independent
of the final \(r,R\). The high energy is \(O(r^2)\) in the long
narrow regions of ordinary tubes and \(O(rR)\) in guards.
Small enlargements do not change these area orders. Thus its
total energy is \(O(r^2+rR+\eta)=O(r^{3/2}+\eta)\).
These primal and dual estimates are for the actual scalar
cell problem, not a reduction to a resistor network.

## Consequences and limits

For a sequence \(r\downarrow0\), the ratio diverges if and
only if \(\eta/r\to0\) in this architecture.
If \(\eta\) lies well between \(r^{3/2}\) and \(r\), the ratio
is of order \(r/\eta\), while at \(\eta\lesssim r^{3/2}\)
it saturates at order \(r^{-1/2}\).
If \(\eta\gtrsim r\), the ratio is bounded; the two-sided
estimates alone do not imply convergence to one at that scale.
A separate comparison gives convergence to one for
\(\eta\gg\sqrt r\): the total high-phase fraction of each sample
is at most \(C R\), since all merge stripe volumes are \(O(R)\)
and the long separated tube volumes are \(O(R^2)\).
The signed-band volume changes are \(O(r)\).
Both directional conductivities are then between
\(\eta\) and \(\eta+C R\) by the constant-field test and
the positivity lower bound. Thus
\(|K_{A,xx}/K_{B,xx}-1|\le C R/\eta\).
This includes every fixed positive \(\eta\).
No claim is made about convergence to one in the remaining
intermediate range \(r\ll\eta\lesssim\sqrt r\).
