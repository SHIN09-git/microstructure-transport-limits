# Independently selectable geometric edits with exact seven-point matching

Research draft. For any fixed positive integer \(N\), two families of
connected periodic three-dimensional two-phase geometries admit \(N\)
independent, nontrivial shape modifications in **each** specimen,
chosen in disjoint banks. Every pair, even across different families
and choices, matches all binary word laws through order seven at every
real offset, phase volumes, oriented interface normal-area measures
and all six true phase winding-cut areas. All phases wind in all
coordinates. Across the two families the directional conductivity ratio
can be arbitrarily large at positive jointly increasing contrast,
uniformly over the choices. The local allowed width changes can have
amplitude \(O(\zeta r)\), with model reach comparable to \(r\).
The changes are repeated according to a prescribed finite
arithmetic code, not arbitrary changes to individual physical points,
nor a manufacturing tolerance.

## Geometry and the untouched backbone

Start from the [seven-deck nominal layout](https://github.com/SHIN09-git/microstructure-transport-limits/blob/a6a8fd70278cfe971be1da3e867139361e8542a4/edge-transport/seven-deck-matched-gates.md)
and [thick guards](https://github.com/SHIN09-git/microstructure-transport-limits/blob/c466da3d4be003b3875ecec26cfe2e05f18b26af/edge-transport/seven-deck-reach-envelope.md).
The 1080 original rows in each transverse macrocell stay in a backbone
bank. The two transport classes have the original global signs with
\(D=(-1)^{c_0}XYZ\), where \(c_0=0\) and \(c_0=1\) distinguish
the classes. Keep the common seam and merge layers, with ordinary
maximum radius \(R\), minimum radius \(r\), and guard stadium
minor width proportional to \(r\). Use concentric changes and nested
strong/weak profiles everywhere. The physical number of axial
macrocells rises below but remains fixed for every fixed \(N\);
widths are then chosen small relative to all the fixed spacings.

Reserve \(N\) additional ordinary y-row positions in each transverse
macrocell, one per module, and use the original z bands. The row
banks are disjoint. Each new row has eight fixed isolated gate slots.
On one fixed-length interval disjoint from all these slots and merges,
the additional rows stay at radius \(2r\) regardless of their
labels, so they cannot spoil the upper transport test. In the
encoded slots their two profiles can be chosen to differ by at
most \(\zeta r\), with typical plateau radii \(2r, (2+\zeta)r\).
Away from the slots the profiles use a fixed common taper to the
seam radius \(r\) and common merge radius \(R\). For \(R\gg r\)
these are nested underneath the same ordinary maximum profile;
they add no new projection beyond the original guard envelope.
The perturbations are supported away from every seam/merge and
produce regular smooth profiles with the same scaled derivative
bounds. The underlying gap slices, merge grid, minimum-seam
footprints and the two maximizing guard slices extend to the
new finite row list without changing the proof of the continuum
cuts. Both phases still wind and are connected; reach is
comparable to \(r\) by the same bounds and the protected
radius-\(r\) seam. Every added radius change fits within its
enclosing \(\zeta r\) signed band, by same-section containment
of concentric disks; no arbitrary signed-band change is
asserted to preserve exact word laws.

## Independent cyclic code in each module

For each module \(j=1,\ldots,N\) choose a different prime
\(q_j>5\). Choose four private primes \(p_{j,u}>q_j\),
\(u=1,2,3,4\), with all private primes distinct, greater
than 5, and distinct from all \(q_j\). Multiply each original
axis macroperiod by \(\prod_jq_j\); also multiply the x
macroperiod by all the private primes. On the three independent
uniformly translated integer macro-indices, use the residues
\(X_j,Y_j,Z_j\) from the y,z,x indices respectively modulo
\(q_j\). The fourth signal is
\[
D_j=X_j+Y_j+Z_j+c_j \pmod {q_j},
\qquad c_j\in\mathbb Z_{q_j}.
\]
Use as \(P_{j,u}\) the x index modulo its corresponding private
prime. The primeness choices and Chinese remainder theorem
make all new free variables and all new private variables
jointly independent and uniform, and independent of the free
and private variables of the original backbone.

For a role with signal \(S\) and private residue \(P\),
the detector is strong iff \(P=0\). The carrier is strong iff
\(P\in\{0,\ldots,q_j-1\}\) and \(S=P\bmod q_j\).
Every private residue is a priori equally likely; the inactive
ones always give a weak carrier. Both detector and carrier
have strong marginal \(1/p_{j,u}\). At the fourth carrier
any switch \(c_j\) changes the label on some macro-indices
with \(P_{j,4}=0\) and an appropriate sum of the free residues.
The two gate profiles differ on positive volume there and
belong to this module alone. Thus each family has
\(\prod_j q_j\) geometrically distinct labelled media in the
registered unit torus, with all choices independently attainable.

## Cancellation under arbitrary real offsets

Condition on the three fractional macro-coordinates of the
uniform origin. Each probe is thereafter common, a backbone gate,
or one specific new detector/carrier with a fixed macro-index
shift. A shift translates its private residue and each free
signal, with known offsets. No other relation changes.
For the carrier, the finite Fourier coefficient at frequency
\(t\in\mathbb Z_{q_j}\) as a function of its signal is
\[
b_t(P)=q_j^{-1}1_{\{P<q_j\}}\exp(-2\pi i tP/q_j).
\]
For each \(t\ne0\), its private mean vanishes exactly (sum over the
\(q_j\) active residues); this persists under all the fixed shifts.
This use of an inactive residue set is important: the private
prime need not be divisible by \(q_j\).

In any product of at most seven phase indicators, average the
terms of the expanded finite Fourier sums. Within a module any
dependence on \(c_j\) requires that the sum \(t_4\) of fourth-role
frequencies is nonzero. Averaging over that module's three free
residues forces the frequency sums of the other three roles
all to equal \(-t_4\), which is also nonzero. There must therefore
be a nonzero-frequency carrier in each of the four roles.
If that role occurred in only one total factor (detector,
carrier, whether repeated or not), the factor's private mean
would be zero. Surviving switch-dependence requires at least
eight factors **within that module**. Products involving several
modules cannot cancel its free-sign averages with other
modules, by CRT independence. The original backbone already
has the identical order-seven property under its own switch.
Together these facts prove exact joint full word agreement at
every real offset tuple through order seven, via complementation
and product-moment expansion.

All local radii that can differ are translated versions of fixed
profiles isolated from the background smoothing. Equal strong
marginals also mean equal finite counts of each profile per
role/row across the complete integer macrogrid, giving exact
volume and oriented normal-area equality. Cut attainment
does not rely on those counts: the protected common seam,
maximizing merge and guard slices retain their identical
pointwise indexing domains for straight-loop projection.
These are the true winding cuts, not just chosen flat cuts.

## Uniform transport separation and statistics above order seven

The strong backbone has one all-strong original branch per
axial macrocell, joined via common merge stripes; it does not
use any auxiliary bank. The published Piola proof gives energy
at most \(C_N(1/r+1/R^2)\) for unit flux, keeping the route
inside the high phase regardless of the codes. In the other
family every original row in every axial macrocell has a
weak core in which to place its voltage drop. Every new row
has its own fixed narrow interval, so give it a drop there instead.
Use the same merging plateau and outer cutoffs separated from
guards. For fixed \(N\), tube/guard spacings can fix the smooth
cutoffs uniformly for all sufficiently small \(R\); their low
energy is at most \(C_N\eta\) and no high energy occurs at
their transverse transitions. The high energy in the weak
original and permanently narrow auxiliary cores is \(O_N(r^2)\);
the common guard term is \(O_N(Rr)\). Thus for all independent
choices
\[
\frac{K_{A,xx}}{K_{B,xx}}
\ge \frac{c_N}{(1/r+1/R^2)(r^2+Rr+\eta)}.
\]
For example \(R=\sqrt r,\ 0<\eta\le r^2\) gives a bound
\(c'_N r^{-1/2}\) as \(r\downarrow0\). This uses positive
but jointly increasing contrast, and only the indicated
transport direction. Constants may degrade with the enlarged
fixed macrogeometry; there is no uniform claim as \(N\) grows.

For any finite word order \(k\), common-origin coupling bounds
the discrepancy by \(k\) times the geometric label difference.
Only a finite list of gate windows change. Across the two classes
the original gates differ on \(O_N(R^2)\) volume; independently
switching any auxiliary choices changes at most \(O_N(\zeta r^2)\)
volume by its concentric width change. Thus the full order-eight
TV is uniformly \(O_N(r)\) across classes with \(R=\sqrt r\),
and at most \(O_N(\zeta r^2)\) within one class. No exact formula
for the new \(D_8\) supremum or real sample measurement is claimed.
