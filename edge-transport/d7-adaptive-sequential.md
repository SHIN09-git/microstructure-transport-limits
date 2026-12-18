# Noise-optimal adaptive stripe registration by rare-positive screening

Research draft. In the model of the [two known nominal thick seven-deck
templates](https://github.com/SHIN09-git/microstructure-transport-limits/blob/0458a9798e44336446f065bbc62a0bd35a823b7a/edge-transport/d7-adaptive-registration.md)
with \(R=\sqrt r\), known orientation, unknown arbitrary translation,
and fresh independent symmetric bit errors of probability \(p<1/2\),
the full registration and classification can be accomplished with
worst-case budget
\[
O\bigl(R^{-1}g^{-2}\log(2/\alpha)\bigr),\qquad g=1-2p ,
\]
and error at most \(\alpha\), if a lower bound on \(g\) is known.
Use that lower bound in the budget when it is not the actual gap.
For \(p\ge1/4,\ 0<\alpha\le1/4\) this matches the
[adaptive KL lower bound](https://github.com/SHIN09-git/microstructure-transport-limits/blob/777975e1e6466a67ac4bd6e0197b9c69a126592e/edge-transport/d7-adaptive-noise.md)
in its dependence on length scale, noise and confidence, for this
specific finite architecture. It removes the extra scale logarithm
from simulating every location at the same accuracy. It does not
apply to correlated or persistent errors, unknown templates,
loss of the common stripe geometry, or laboratory instrumentation.

## A uniformly sparse search transcript

The deterministic noiseless registration sweeps fixed-resolution
x positions and a z mesh of order \(R\) to find horizontal stripes,
then sweeps a y mesh of order \(R\) at the recovered x-center for
vertical stripes. Each effective stripe test is the AND of two
ideal phase labels at a known separation. The total number \(J\)
of sweep positions is at most \(C_0/R\). The number of **truly
positive** stripe tests among those positions is at most a constant
\(K_0\) independent of \(r,p,\alpha\): at every fixed x the finite
strip list has widths at most \(C R\) and the scan mesh is
a fixed small multiple of \(R\). This fact remains true at any
vertical-sweep x-coordinate produced by noisy preliminary tests,
so it is valid on erroneous histories as well. Transfer to the
known ordinary rows and the final fixed list of gate reads
does not call another growing-length scan. Axial refinement is
via prescribed-depth bisection (with a failure declaration if
the expected bracket is absent), requiring \(O(\log(2/R))\)
point locations irrespective of previous errors.

## Screening one AND bit without uniformly high repetition

At one fixed stripe test, define a meta-report by measuring
each of the two raw labels \(O(g^{-2})\) fresh times,
taking its majority and then their AND. Hoeffding with fixed
constants makes the meta-report's error probability at most
\(1/8\), whether the true answer is zero or one. Repeated
meta-reports use disjoint channel draws. Let a signed random walk
start at zero, incrementing by +1 for a positive meta-report
and −1 otherwise. Stop at the first hit of the integer barriers
\(-A\) and \(B\), returning the corresponding bit. Take
\(A\) a fixed large integer with \(K_0 2^{-A}\le1/32\)
and \(B\) a ceiling of \(\log_2(32(C_0/R+1))\).

For a true negative test, \(2^{S_t}\) is a nonnegative
supermartingale because the probability of a positive step is
at most \(1/8\) and \((1/8)2+(7/8)/2<1\);
for a true positive test use \(2^{-S_t}\). The corresponding
wrong-barrier probabilities are at most \(2^{-B}\) and \(2^{-A}\).
These bounds follow from optional stopping at the barriers
with a deterministic time cap, then letting the cap increase.
The expected walk length is at most \(4A/3\) for a true negative
and \(4B/3\) for a true positive. For example under a negative
test the conditional mean increment is at most \(-3/4\);
at the \(t\)-capped stopping time \(T\wedge t\),
\(-A\le\mathbb E S_{T\wedge t}\le-(3/4)\mathbb E(T\wedge t)\).
The analogous positive inequality uses the upper bound \(B\).
This also proves almost-sure absorption and finite mean.

Across the sweeps, union bounding false positives over
\(J\le C_0/R\) positions and false negatives over
\(K_0\) eligible positions gives total error probability at most
\(1/16\). This conditional union argument remains valid for the
vertical sweep selected from earlier histories; the expected true
positive count is bounded by the same pathwise \(K_0\).
The sum of expected raw reads is at most
\(C g^{-2}[J A+K_0 B]=O(g^{-2}/R)\).
Only the rare authentic positives pay the growing screening cost.

## Fixed budget and high confidence

Perform refinements and the final gate tests with repeated
majorities of \(O(g^{-2}\log(2+\log(2/R)))\) reports per raw
position, enough by a union bound to make the probability of
any refinement/final decoding error at most \(1/16\).
The number of these raw positions is bounded by
\(O(1+\log(2/R))\) along every branch (including failure
paths); the resulting overhead is
\(O(g^{-2}(1+\log(2/R))\log(2+\log(2/R)))=O(g^{-2}/R)\)
for all sufficiently small \(R\).
Whenever the true bracket or center signature cannot be
parsed, return an arbitrary class; on a completely correct
ideal transcript this cannot occur.

The above expected total bound is uniform over templates and
translations. Abort a run after a fixed sufficiently large
multiple of that bound, returning any class; Markov's
inequality adds at most \(1/16\) to its error. One truncated
run therefore succeeds with probability at least \(13/16\)
at a deterministic worst-case budget \(O(g^{-2}/R)\).
Repeat independently, keeping the same physical sample with
fresh channel draws, and take a majority of
\(O(\log(2/\alpha))\) decisions. This gives the stated worst-case
budget and uniform guarantee. No independence of the **material**
between runs is used; only its fixed underlying template
and the redrawn channel errors.
