# Protected geometry and probability filtration used by the upper bound

Use the published [nominal stripe AND extraction](https://github.com/SHIN09-git/microstructure-transport-limits/blob/0458a9798e44336446f065bbc62a0bd35a823b7a/edge-transport/d7-adaptive-registration.md).
Take the two y positions separated by a displacement bounded away from
all differences among the finitely many nominal y centers modulo the
macroperiod. At least one actual y-coordinate remains outside every y
score collar, regardless of its residual displacement ≤sigma.
If the nominal xz point is more than sigma inside the isolated
horizontal stripe, both actual xz coordinates stay inside, so smooth
max dominance forces high labels. If farther than sigma outside,
the guaranteed far-y endpoint is low: the other score families are
inactive there. This gives erosion/dilation bracketing for the AND,
including per-read differing jitters; swap y and z for vertical.

Choose x mesh h much smaller than fixed merge spacing and the shortest
gate plateau, and transverse mesh and sigma both ≤epsilon R/10.
Group transverse positives by a fixed gap threshold smaller than distinct
band separation. Guards give span ≤2(r+sigma). At an x interior of an
ordinary stadium, the erosion still yields width ≥2(R-sigma-epsilon R/10)
between outer sampled highs. Filter groups by span (2-epsilon)R.
Each ordinary passing midpoint is within sigma+epsilon R/2 of its true
center, since all its extrema stay within the enlarged bounding strip
of width 2(R+sigma). At the estimated ordinary z center, the common x
stadium contains the central interval to within O(R) of the nominal ends
(by the inner rectangle, the estimated z point has fixed fractional
clearance), and no positives occur beyond either end by more than sigma.
A group midpoint on the x mesh thus determines its center within O(R+h)
and the already queried vertical array there is in the flat wide plateau.
Its ordinary y center runs and asymmetric circular row spacing give the
fractional y shift within O(epsilon R). All this inference uses the
existing two stripe arrays; no intermediate requests are necessary.

For the [public protected backbone decoder](https://github.com/SHIN09-git/microstructure-transport-limits/blob/d6677be60a3bed495c5600710e6ae527f4c16280/edge-transport/coded-family-two-batch-prediction.md),
address one macrocell and sample the eight gates of its original rows
at transverse radius R/2 in their fixed axial plateau interiors. With
h and epsilon sufficiently small, both the registration error and the
per-report residual leave all samples in the correct axial plateau
and strictly between r and R. All strongest-row possibilities are
checked; the remaining integer macrocell ambiguity is irrelevant.

Within a measurement batch, fix the order ahead of results.
For each stripe site's two raw endpoints take the complete group of
repeats at the first endpoint consecutively, then the complete group
at the second. Just after each actual point has been chosen and given
the full preceding history (including positions and reports), the
probability of a flip is bounded by (1-gamma)/2. At a protected
endpoint the true bit is invariant over its uncertainty set; the
conditional probability bound can be iterated in the exponential
moment for that block. Thus ordinary majority tails hold conditional
on the past, despite non-IID flips and possibly history-dependent
coordinate perturbations. At an AND-positive protected test both
endpoint bits are stable; at an AND-negative protected test only the
far endpoint needs stability. A miss in the other endpoint cannot
force false positive if that guaranteed low majority is correct.

For H=log(8/alpha)>M, the claimed two-batch fallback is self-contained:
in the first batch evaluate all O(M) stripe groups of the above fixed
arrays with O(gamma^-2(log(4+M)+H)) repeats per raw endpoint.
A union bound over stable endpoint decisions produces the required
erosion/dilation brackets. Decode the register without further queries
and in the second batch allocate O(gamma^-2 H) repeats at the
constant number of protected gate sites. The total is
O(gamma^-2 M(log(4+M)+H))=O(gamma^-2 MH), leaving the third batch
empty. This is the strict two-batch plan, not sequential screening.
