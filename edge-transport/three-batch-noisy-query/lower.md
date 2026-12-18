# Three-batch lower bound for noisy nominal thick D7 registration

Use the known fixed nominal thick D7 templates of the
[two-batch geometric lower bound](https://github.com/SHIN09-git/microstructure-transport-limits/blob/872b146573f8907005eb8bb546c625098423ce78/edge-transport/two-batch-noisy-query-lower/theorem.md).
The translation is uniform, classes equally likely, and each phase
report has independent symmetric error p in [1/4,1/2), g=1-2p.
For any fixed Bayes advantage a>0, a strictly three-batch algorithm
requires worst-case total n=Omega_a(g^-2 R^-1 log log(4/R)) reports.
This holds even after revealing the full x translation and the
fractional y,z offsets within the two address grids. A batch's
locations and repetitions must be fixed before its first report.
The proof is for nominal known templates, not open-ended microscopy.

## Notation and basic counting

Condition on the revealed values as in the two-batch proof (and on
independent strategy seeds where convenient). There remain independent
uniform y,z integer addresses U,V in [M], M=floor(1/R). At each fixed
spatial probe, a positive ideal bit in either class implies that
U belongs to a set of size O(1) or V belongs to a set of size O(1).
A diagnostic bit, meaning that the two corresponding phase labels
differ, requires both addresses in respective O(1)-size sets.
Both claims hold uniformly over arbitrary coordinates, including
the guard/merge scores: globally the high support is in the union
of y and z bands, and template difference is confined to their
intersection at isolated gate windows. Set s=ng^2.

Use repeatedly the elementary list bound under side data T:
for a uniform K-address W and list L(T) of size ≤h<K,
Pr[W in L(T)] log(K/h) ≤ I(W;T)+log(2).
This follows by binary data processing against independent copies.
If T includes revealed data, the statement remains valid since
those data are independent of the address and the same size bound
applies in each conditional problem.

## Harmonizing the first two transcripts

It suffices to rule out s≤c_a M log log M, for a suitably small
constant c_a and large M. First replace template B's first report
batch by template A's reports with fresh noise. Keep the true B
conditional law in future batches, as a function of address and
the modified transcripts. This replacement costs TV O(sqrt(s/M^2))
by the same augmented-address KL as in the two-batch proof; the
subsequent kernel cannot enlarge it. Write T_1 for the now common
first reports plus revealed data and seed. By comparison to noisy
all-low first reports, I((U,V);T_1)≤C s/M.

At a fixed T_1, let d(a') count future second list entries that
are diagnostic at address a'=(u,v). At most C n diagnostics are
counted across the full address grid (each probe contributes to
at most C addresses). On light addresses with g^2 d(a')<epsilon,
the true A and B second-report laws have TV ≤sqrt(2 epsilon) by
conditional product KL. The list of heavy addresses has size
≤C s/epsilon and hit probability o(1) for fixed epsilon and
s=O(M log log M): use the list bound with K=M^2 and information
I((U,V);T_1)≤C s/M. Thus replace B's second batch by true A
reports with TV cost at most sqrt(2 epsilon)+o(1), keeping its
true B conditional third batch. The full first two report laws
now agree under both classes, but that common transcript can
still reveal positions.

## Truncating position information in batch two

Given T_1, count for each u the number N_y(u) of second list probes
whose y-band can contain u, and define N_z(v) analogously.
The total counts over each coordinate are at most Cn.
For lambda=kappa log M, declare y-heavy those u with
g^2 N_y(u)>lambda, and similarly z-heavy. Each one-dimensional
list has size at most C s/lambda. By the list bound in dimension M,
the probability that either true coordinate is heavy is at most
\[
\frac{2(C s/M+\log 2)}{\log(M\lambda/(C s))},
\]
whenever the denominator is positive (empty lists need no bound).
For fixed kappa>0 and s≤c_a M log log M, the denominator is
asymptotic to log log M, uniformly in the sense of a lower bound;
this hit probability is O(c_a)+o(1). Use data processing
I(U;T_1),I(V;T_1)≤I((U,V);T_1).

On the event that either true coordinate is heavy, replace the
second batch by noisy all-low reports in both common experiments.
This is a purely analytical truncation, not an available laboratory
decision; under the shared address/T_1 law it costs at most its
event probability in each full law. On every other address,
the second batch has at most N_y(U)+N_z(V) high bits under A,
and thus its conditional KL against the same all-low reference
is at most C lambda, by the union-band property and the fresh
flip channel. On replaced addresses that KL is zero. Chain
rule and conditional mutual-information domination by this
reference yield
I((U,V);T_1,T_2^trunc) ≤ C s/M+C lambda.
This bound does not assume address independence *after* T_1.

## Third batch and constants

At each truncated transcript the third list is fixed. For each
address let d_3 count diagnostic sites in this list. Again
sum d_3≤Cn, so the heavy list {g^2 d_3≥epsilon} has size
≤C s/epsilon. On light addresses the conditional TV of the
remaining reports is ≤sqrt(2 epsilon); on heavy addresses use
one. Integrating and applying the list inequality with K=M^2,
the final TV of the truncated experiments is at most
\[
\sqrt{2\epsilon}+
  (C s/M+C \kappa\log M+\log2)/\log(M^2\epsilon/(C s)).
\]
The last denominator is at least c log M for large M.
Choose epsilon small in terms of a, then kappa small in terms
of a, and finally c_a small enough that the cost of the
one-coordinate heavy events is also small. The first batch
replacement is o(1); the second replacement and both
truncations have the bounds above. By triangle inequality the
unmodified total variation is strictly below 2a, contradicting
the assumed Bayes advantage. This proves the required order.
At zero noise the proof is invalid and the noiseless two-batch
upper bound remains consistent. A worst-case guarantee with
bounded position jitter includes this zero-residual experiment.
