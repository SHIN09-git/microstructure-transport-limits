# A provable adaptive separation via the common merge stripes

Research draft. In a suitably spaced nominal
[thick seven-deck pair](https://github.com/SHIN09-git/microstructure-transport-limits/blob/c466da3d4be003b3875ecec26cfe2e05f18b26af/edge-transport/seven-deck-reach-envelope.md)
with \(R=\sqrt r\), known orientation, unknown arbitrary translation,
and noiseless point reads, a deterministic adaptive procedure
identifies the template in \(O(r^{-1/2})\) reads. For constant
classification advantage under equally likely templates and uniform
translation, \(\Omega(r^{-1/2})\) adaptive reads are necessary,
whereas every nonadaptive procedure needs \(\Omega(r^{-1})\).
The upper bound is specific to exact common accessible merge
stripes and to nominal geometry; arbitrary perturbations, read
noise, and actual microstructure measurement are not covered.

## Isolating each common stripe family with two reads

Use the published score construction. For the smooth maximum choose
an even convex-kernel smoothing of the maximum that is no smaller
than each argument and equals the sole isolated dominant argument
when the others are separated inactive. The fixed normalized clip
makes the latter condition automatic a fixed distance from the
tube and vertical stripe bands (shrinking \(R\) if needed).
Keep finite ordinary row centers and band centers, and guard centers,
with fixed minimum spacings. Choose a physical y displacement \(b_y\)
whose residue modulo a y macrocell avoids the finitely many ordered
center differences, including zero. For all sufficiently small \(R\),
at least one of \(y,y+b_y\) is outside every ordinary and guard y
band, even with the unknown translation. There both the local tube
score and vertical merge stripe score are inactive. At that location
the phase label is exactly the horizontal merge stripe label, which
depends only on x and z. If the horizontal stripe is high, both
points are high since smoothing is monotone and dominates the
horizontal score. If it is not high, the point away from both y
score families is not high. Thus the AND of the two labels is
exactly membership in the isolated horizontal stripe family.
At points on boundaries use the same strict positivity convention.
Interchanging y and z gives the vertical family with another
fixed displacement \(b_z\). All geometric displacements are known;
no preliminary registration is required for the AND identity.

## Coarse search then adaptive refinement

The horizontal family consists of disjoint known stadium sections
in xz, each centered at an axial merge center and an ordinary or
guard z coordinate, and replicated without changing their relative
centers. Its ordinary bands have z halfwidth \(R\) on a fixed-length
interior axial interval; guard bands have width \(O(r)\) everywhere.
Sweep a fixed-resolution x grid and a z grid with mesh \(\epsilon R\)
for fixed small \(\epsilon\), using the horizontal AND. The x grid,
independent of \(r\), necessarily intersects a central plateau of
some x stadium for any translation. On this sweep detect a contiguous
run of high z samples of length at least \(R\) (in physical units);
guard runs are narrower. For any ordinary run that meets this test,
the midpoint of its two endpoints estimates the ordinary z center
to \(O(\epsilon R)\), since the transverse stadium section is symmetric
at every x and other strips are at fixed separation. This costs
\(O(1/R)\) reads. At this estimated z center, the inner axial
stadium interval remains of fixed positive length with its exact
symmetry about an axial merge center. A constant-resolution x grid
can bracket both ends of the component already found, and bisection
then recovers their midpoint to \(O(\epsilon R)\) at a cost
\(O(\log(1/R))\). Because the ordinary z band is unique in a
z macrocell, both recovered centers give the corresponding
fractional macro shifts.

At the estimated x merge center, the vertical stripe sections
are now fully in their plateau, with cross widths \(2R\) for
ordinary y rows and \(2r\) for guard y rows. Scan in y on mesh
\(\epsilon R\), using the vertical AND, and estimate all ordinary
centers by interior runs. Choose the original row coordinates so
their ordinary cyclic spacing signature in a macrocell has no
nontrivial cyclic symmetry (e.g. choose the spacings generic
and distinct). Exact row positions can be fixed once at arbitrary
finite row count, and the original geometry requires no symmetry
there. Matching the ordered center gaps to this known signature
then identifies the shift modulo a y macrocell to \(O(\epsilon R)\),
for sufficiently small \(R\): all false cyclic signatures are
separated by a fixed positive gap, and guard runs are too short
to enter this list. The extraction and matching use \(O(1/R)\) reads.

The three recovered fractional cells are sufficient; which particular
integer macrocell they index does not matter. Take any one addressed
macrocell. For every original y backbone row in it, read its eight
gate labels in the fixed plateau interiors at transverse radius
\(R/2\). Errors \(O(\epsilon R)\) in registration keep that point
between \(r\) and \(R\) for small \(\epsilon\) and \(r/R\), so
“high” is exactly strong. In one specimen exactly one row in
each macrocell is all strong; in the other none is. Checking the
fixed finite list therefore identifies the template at constant
additional cost. The macro-index shifts cannot change these two
properties. This completes the deterministic worst-case upper bound.

## Lower bounds in the equal-prior model

In the unit cell, \(|H_A\triangle H_B|=O(r)\) and
\(\max(|H_A|,|H_B|)=O(\sqrt r)\): changing ordinary gate
regions have tube area \(O(R^2)\), while the larger common stripe
volumes are \(O(R)\). For equal priors with the same uniformly
random translation coupled across templates, any fixed list of
\(n\) queries differs in transcript with probability at most
\(n|H_A\triangle H_B|\) by a union bound. Randomizing that
list cannot increase this bound. For any adaptive strategy,
condition on its seed. Its all-low path is a fixed list
of at most \(n\) coordinates, and each specimen follows it with
probability at least \(1-n\max(|H_A|,|H_B|)\); a first high
hit would have to occur at one of those offsets. The common
leaf mass gives the latter upper bound on transcript TV.
Since the Bayes advantage is half that TV at optimum,
the requisite orders follow. This separates the two ideal
query models without claiming that an efficient general-purpose
registering algorithm or a physical fabrication procedure exists.
