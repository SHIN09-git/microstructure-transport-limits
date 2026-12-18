# Two batches really do cost a scale logarithm on a nominal thick D7 pair

Use a fixed [nominal thick-guard D7 pair](https://github.com/SHIN09-git/microstructure-transport-limits/blob/c466da3d4be003b3875ecec26cfe2e05f18b26af/edge-transport/seven-deck-reach-envelope.md) with R=sqrt(r), known layout
and orientation, unknown uniform translation and equal class prior.
No positional error is needed for this lower bound. Label errors are
fresh, independently symmetric p-flips, p in [1/4,1/2); g=1-2p.
A strict two-batch algorithm fixes the whole first list before seeing
any reports and the whole second list once the first transcript is known.
With deterministic worst-case total budget n (not mere expected cost), achieving fixed Bayes advantage a>0 requires
Omega_a(R^-1 g^-2 log(2/R)).
For fixed p this matches the two-batch upper order R^-1 log(2/R);
the sequential adaptive budget is only order R^-1 at fixed error and p.
This is not asserted for general material images.

## Global high support versus changed gate support

Let Y_R and Z_R be unions of O(1) intervals of width at most C R
around all ordinary or guard row/band centers, including the normalized
score collars. Constants depend on the fixed geometry. Every positive
horizontal merge stripe has z in Z_R, every positive vertical merge
stripe has y in Y_R, and every tube meets both restrictions. If y and z
are both outside these bands, all score classes are at the common
negative plateau. The architecture's dominant smooth maximum remains
negative on this constant input (the fixed smoothing width is smaller
than the plateau depth). This statement covers overlaps and smoothing;
no decomposition of the indicator inside the bands is needed. Hence
both high sets lie in {y in Y_R} union {z in Z_R}.
Both phases agree in the complete merge collars, guards, protected
seams and common tube geometry outside the isolated mutable gate
windows. A gate's nested disk changes never leave its ordinary row
and band. Thus the *symmetric difference*, unlike either high set,
lies within {y in Y_R} intersection {z in Z_R}. Exact D7 is not
needed for this argument; it is a separate property of the same pair.

Let M=floor(1/R). For the uniform torus translation write its y,z
components independently as residuals in [0,1/M) plus independent
uniform integer multiples U/M,V/M. Reveal the two residuals and the
full x translation before the experiment; these are extra information,
independent of U,V and class. Fix these revealed values and the
algorithm seed. Any circle interval of width C R contains at most
C' grid shifts, uniformly in its position and residual. For any fixed
physical probe, either template is high at at most C'' M of the M^2
addresses (union), while its class can change the ideal bit at at
most C'' addresses (intersection). These bounds are pointwise for
all probes, including boundary queries, not typical-position estimates.

## Information and two-batch constraint

Modify the first batch so it always uses the ideal phase labels of
template A, with fresh flips. Conditional on the address and first
fixed list, original class B and modified B report laws disagree only
at diagnostic coordinates; KL pays at most 4g^2 there. Revealing the
address, averaging their expected count O(n/M^2), then dropping the
address if desired bounds TV by C sqrt(n g^2/M^2) by Pinsker.
The comparison of complete experiments uses the same Markov kernel
from address and first reports to all second reports and the decision:
it selects the second list using the reported T and generates *true*
class-B second bits with the same fresh channel. Thus the TV bound
remains valid for the final decision. Modified first transcript T
includes the revealed offsets and seed and has the same joint law
with address under both classes.

Compare the KL of the modified actual first-batch reports (numerator) at each address to independent noisy
all-low reports at the same fixed list. At a high location the
per-report KL is g log((1-p)/p)<=C g^2 on the stated p range.
The high probability per coordinate is O(1/M); average and add the
conditional product-law KL to obtain I((U,V);T)<=C n g^2/M.
This is conditional on any revealed data/seed, hence also after averaging.

For each T and address a let d_T(a) be the number of diagnostic
second-batch coordinates in that fixed list, counting repetitions.
Then sum_a d_T(a) <= Cn, because each coordinate is diagnostic
for only C addresses. Let the heavy list S(T) consist of addresses
where g^2 d_T(a)>=epsilon, and choose epsilon>0 depending only
on the required advantage. The list has size at most C n g^2/epsilon.
Given the address and first transcript, the two second-batch report
laws are products over the same fixed locations, so their TV on a
light address is at most sqrt(2 epsilon), by conditional KL and
Pinsker. On heavy addresses simply upper-bound TV by one.
Integrating over the common (address,T) law gives final Bayes
advantage at most
C sqrt(n g^2/M^2) + [sqrt(2 epsilon) + Pr(heavy hit)]/2.

Under the product of the address and transcript marginals the heavy
hit has probability at most C n g^2/(epsilon M^2). Binary data
processing yields
Pr(heavy hit) log(epsilon M^2/(C n g^2)) <= I((U,V);T)+log 2
when the logarithm is positive. If n g^2 >= M^(3/2) then the lower
bound follows directly for large M. Otherwise the first-batch TV
cost is o(1), and the logarithm is at least c log M. Choose epsilon
small in terms of a so fixed advantage forces Pr(heavy hit)>=a.
The first-batch information estimate now yields n g^2>=c_a M log M.
All constants are uniform as g tends to zero. At zero noise the
comparison is invalid because the reference no longer has full support.
The lower bound applies to worst-case residual coordinate jitter
guarantees by choosing zero residuals in the lower-bound experiment.
