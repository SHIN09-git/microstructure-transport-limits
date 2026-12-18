# The first visible word in the eight-gate transport construction

Research draft; finite periodic continuum geometry. The nominal four-role
matched-gate construction with 1080 transverse row types can be chosen so
that its entire binary word tables agree through length seven. At length
eight, one specified tuple attains the supremum over all real offsets:
\(D_8=128q/1080>0\), where \(q\) is the volume of the strong-minus-weak
mutable set of one gate stage (all its translated copies on the unit
torus). This does not require a conducting measurement or a voxel
discretization. Independent postconstruction edits are not covered.

## Separating the axial stages without changing the geometry proof

Use the nominal D7 matched-gate construction: torus macro indices
((i,j,k)\in\mathbb Z_{30}\times\mathbb Z_6\times\mathbb Z_6)
for (y,z,x). The independent free signs are
(X=(-1)^i,Y=(-1)^j,Z=(-1)^k), with the fourth sign
(D=(-1)^cXYZ) for specimen (c\in\{0,1\}).
The four private residues are (i\bmod3,j\bmod3,k\bmod3,i\bmod5).
They are independent uniform, and jointly independent of the three free
signs by the Chinese remainder theorem. A row denotes a chosen target
sign quadruple of product +1 and chosen residues (ell), one per role;
there are (8(3\cdot3\cdot3\cdot5)=1080) rows per transverse macrocell.

For each role a detector is strong iff (P=\ell); a carrier is
strong iff ((P=\ell,S=a)) or ((P=\ell+1,S=-a)). Relative
to the axial macrocell choose stage centers
(p_j=2^j/2048), (j=0,\ldots,7), after a common shift into
the interior away from seam/merges. The eight fixed stage roles are all
distinct, two per role, detector and carrier respectively. Choose
identical translated gate profiles at all eight sites, supported in
(|x_{\rm local}-p_j|<d=1/16384); the common maximum radius is
constant in these neighborhoods. The strong and weak profiles are
nested, strictly different on a positive-volume core, so a changed point
there is the label of that gate, never its complement. All positions of
variation remain separated from the guarded seam and joins. The original
conductivity proof only needs fixed positive lengths for the eight
cores and a finite positive separation. Its constants may change, but
the unbounded-ratio choice of scales is unchanged. The geometric cut,
topology, area, and volume arguments are unchanged.

The ordered nonzero differences (p_j-p_i\bmod1) are all distinct.
Indeed a positive integer difference (2^j-2^i) determines (i) by
its exact 2-adic valuation and then determines (j). Negative differences
occupy disjoint modular ranges from the positive ones. All modular
differences are integer multiples of (1/2048), with cyclic separation
at least (1/2048>4d). Therefore a fixed pair of probe offsets can align
with at most one ordered pair of *distinct* stages, even allowing any
fractional axial origin within the gate supports.

## Full word comparison and attainment

Condition on the three fractional macro coordinates of the uniformly
translated origin, so every observation is common, or depends on one
private role with known index shifts. In a product of labels, a term
distinguishing the two specimens requires an odd number of fourth-role
carrier sign factors, and therefore an odd number of sign factors from
each of the other three roles. A solitary carrier in a role has
conditional term of residue mean zero. Thus any difference at length eight uses at least two mutable
probes for each role and no common probes. Repeated stages
can occur for general offset tuples; the upper bound below also
allows those.

For our witness put every transverse offset equal to zero and
set the axial offsets equal to the eight stage centers minus
the first one, converted to physical lengths by multiplying by
the macrocell length (1/6). The conditioned probe positions
have mutual fractional cyclic distances greater than (2d).
If they are all mutable, they must therefore hit eight
distinct stages. For the first two probes the ordered-stage
pair must be the original ordered pair, by the difference
separation. Applying that fact to the first and each of the
remaining probes forces all eight prescribed stages. These
neighborhoods lie in one interior axial macrocell (all points
there have the same macro index (k)). All eight then align in the
same translated tube row and have the same local gate point;
identical translated profiles guarantee they are simultaneously
mutable on precisely the first stage's mutable set, of measure (q).

On that set the all-high word occurs iff all eight gates are
strong. The detector and carrier together fix one private and one
sign per role. Any row target has sign product +1, so the
conditional probability in specimen A is (1/(8\cdot135)) and
in specimen B zero. At every other fractional origin the
difference in all-high probabilities is zero, since there are
fewer than eight mutable probes. Hence the all-high event
probability difference is exactly (q/1080>0).

All proper coordinate marginals agree for this tuple, by the
order-seven theorem (including offsets after omission); expanding
the complement factors gives the difference of probabilities of
every word as either (q/1080) or its negative, with sign equal
to ((-1)^{\text{number of low letters}}).
Consequently half the sum of the absolute word differences at
this tuple equals (2^7q/1080).

## Uniform upper bound, including repeated hits to a role

For any tuple, once there are exactly two mutable factors per role,
let \(F_i(P_i,S_i)\) be their product, including the two known
residue and sign shifts. For each fixed sign \(S_i\) and each
detector or carrier, there is exactly one allowed private residue
modulo \(p_i\); their conjunction therefore allows zero or one.
It follows that
\[
\left|b_i\right|=\left|\mathbb E[F_i(P_i,S_i)S_i]\right|
\le \frac{1}{2p_i}.
\]
After averaging the independent private residues, the conditioned
all-high difference between the two sign constraints
\(S_4=\pm S_1S_2S_3\) is \(2\prod_i b_i\).
Its absolute value is at most \(1/1080\), whether the factors
are detector/carrier or both come from one carrier stage. If
fewer than two factors in any role are mutable, the dependence
on \(c\) vanishes as above.

If some origins yield a nonzero conditional difference, select one
such origin and two probes that there hit distinct stages (there
are four active roles). The fractional cyclic axial difference
of this probe pair is within \(2d\) of one of the nonzero ordered
stage differences, and not within \(2d\) of zero. For any other
origin with nonzero conditional difference, the same probes
are mutable and must still hit distinct stages; the separation
forces the *same ordered pair*. Thus all viable origins lie
in the pullback of the **one** first-probe stage's mutable
set, whose measure is \(q\), by measure-preserving translation.
This remains true with arbitrary transverse offsets and axial
macro-cell shifts. The total all-high probability difference
at an arbitrary tuple has absolute value at most \(q/1080\).
The identical proper marginals imply its total variation
is exactly \(2^7\) times that absolute difference. Together
with the exhibited witness this proves the claimed supremum.
