# Fixed-batch hierarchy for the noisy thick D7 registration problem

Take the fixed nominal two templates of the
[public two-batch result](https://github.com/SHIN09-git/microstructure-transport-limits/blob/872b146573f8907005eb8bb546c625098423ce78/edge-transport/two-batch-noisy-query-lower/theorem.md).
Let R=sqrt(r), M=floor(1/R), and L_1(x)=log x,
L_{j+1}(x)=log L_j(x), interpreted in the asymptotic large-x
regime for each fixed j. For each **fixed** integer b>=2,
under IID symmetric fresh flips p in [1/4,1/2), g=1-2p,
strict b-batch recognition has order
g^-2 M L_{b-1}(M) at fixed constant confidence/advantage.
The lower bound assumes equal classes and unknown uniform translation,
even if x translation and the transverse grid remainders are
revealed, and uses zero residual positional jitter. The upper bound
is uniform over actual translation, allows residual jitter ≤cR with
the same geometric margins, and needs only conditional flip
probability ≤(1-gamma)/2 after the actual point is chosen, where a
positive gamma is known. Its budget at small error alpha is
O_b(gamma^-2 M [L_{b-1}(M)+log(2/alpha)]).
Combine the iterative-log lower bound with the [public high-noise fully adaptive confidence lower bound](https://github.com/SHIN09-git/microstructure-transport-limits/blob/777975e1e6466a67ac4bd6e0197b9c69a126592e/edge-transport/d7-adaptive-noise.md) for the same IID subclass
to see that confidence dependence is matched in that subclass.
Constants and the starting scale may depend on b and the fixed
geometry. In particular, do not use this result uniformly when
b increases with M. No instrumentation claims are made.

A batch fixes all positions and repeats based only on completed
earlier batches. Budgets in both directions are deterministic
worst-case caps, not expected query counts.

## Upper: b-1 parallel screening rounds, one gate round

Use the [published self-contained stripe geometry and conditional repeat filtration](https://github.com/SHIN09-git/microstructure-transport-limits/blob/6ef7ae39a4fa461fb49ee89de6fe6c8b02a253b2/edge-transport/three-batch-noisy-query/geometry-and-channel.md). In particular the raw endpoints are grouped consecutively and conditioned on the full history after choosing each actual point; the registration brackets and all gate-annulus margins are exactly those of that proof.

On the O(M) preplanned stripe-test sites of the first-batch
registration grid, at most K=O(1) sites can have positive or
position-uncertain stripe membership. For each fixed x slice this
follows from finitely many stripe-band widths O(R) and mesh Θ(R);
there are only a fixed number of x slices. At stable-negative
sites at least one raw probe always reads low before flips, and
at stable positives both always read high. Raw separate-majority
and then AND give error ≤delta at a stable site with
O(gamma^-2 log(2/delta)) raw reports. This follows by the usual
Bernoulli exponential moment bound applied conditionally at each
fresh report, and needs no conditional IID assumption. It holds
for arbitrary preceding histories. Preserve uncertain boundary
decisions as arbitrary brackets, not measurements of a true sign.

Let H=log(C_b/alpha) for a sufficiently large fixed C_b, and
T_j=L_{b-j}(M) for j=1,...,b-1. Start with all sites. In round j,
test every survivor at error probability
delta_j <= min(alpha/(C_b(K+1)), T_{j+1}^-2) for j<b-1,
and delta_{b-1} <=alpha/(C_b M) on the last screening round.
Thus each site costs O_b(gamma^-2 (T_j+H)) reports: for j<b-1,
log T_{j+1}=T_j, and for j=b-1 it is log M+H.
Drop negatives after each round. To impose a predictable cap,
let D_1≤C M be the initial count. If after a nonterminal
screen there are more than K+2D_j delta_j+H survivors, return
an arbitrary class and stop; otherwise use that number (rounded up)
as D_{j+1}. Conditional on the preceding transcript, false
survivors among stable negatives have per-site success probability
≤delta_j even conditional on prior sites' reports. If F is their
count, E exp(F)≤exp((e-1)D_j delta_j) by induction. The tail above
2D_j delta_j+H is therefore ≤exp(-H); at most K further survivors
are possible. For any actual transcript the list to be measured in
a batch is fixed in advance of that batch; the cap acts between batches.

The total chance of losing a stable positive during screens is at
most (b-1)K alpha/(C_b(K+1)); stable-negative survivors at the last
screen contribute at most O(alpha/C_b); caps fail with probability
≤(b-2)exp(-H). On the complementary event the final stripes obey
exactly the erosion/dilation bracket, so known wide-span and midpoint
tests recover the needed fractional shifts. The last batch reads a
fixed finite number of backbone gates in protected plateaus (depending
on the register); its own error is made ≤alpha/C_b by O(gamma^-2 H)
repetitions each. No within-batch feedback is needed.

To bound reports, for H<=M, D_j≤CM (the candidate list never grows);
for j>=2 the preceding cap gives
D_j≤K+1+CM/T_j^2+H. Since T_j≤log M and H^2≤MH, each later
screen costs O_b(gamma^-2 M(1+H)). The first screen dominates
with O_b(gamma^-2 M(T_1+H)). If H>M use the public-style
two-batch high-confidence strategy that repeats all sites to error
alpha/O(M), then reads the protected gates, at cost
O(gamma^-2 M(log M+H))=O(gamma^-2 MH).
The fixed geometry constants and sufficient-small-jitter threshold
are those of the robust stripe registration argument.

## Lower: a common transcript with progressively truncated information

Conditioning on the publicly revealed remainders leaves two independent
uniform addresses U,V in [M]. Geometry and the phase pair obey two
deterministic properties for every probe: (i) the ideal high event
is in a union of O(1) candidate U-values and O(1) candidate V-values;
(ii) the diagnostic event (different ideal bits between classes)
is in the intersection of such sets, and thus at O(1) joint addresses.
These are exactly the band-support bounds in the public two-batch proof.

Set s=ng^2. For fixed required advantage a>0, suppose
s<=c M L_{b-1}(M) with c sufficiently small. Use the usual list
information inequality for any uniform address W in a K-address
space and history T:
Pr[W in S(T)] log(K/h)<=I(W;T)+log 2 if every list has size≤h<K.
Revealed remainders/seed can be part of T and do not affect the
address prior. Each differing ideal bit costs KL at most 4g^2 in
either direction for the stated p; noisy references have full support.

First make batch 1 always use template A, including when the
hypothesis is B. The TV cost for B is O(sqrt(s/M^2)) by
augmented-address product KL because any first position is diagnostic
at only O(1) joint addresses. Keep the future decision rule and
class-B conditional report channels as Markov kernels; this does not
increase comparison TV. The common first transcript T_1 satisfies
I((U,V);T_1)<=C s/M by comparison of modified actual first reports
to noisy all-low reports, with uniform pointwise high probability
O(1/M) from (i), since the first list was fixed.

Inductively suppose the history T_{j-1}, including the revealed
data and all previous modified reports, is a common experiment for
both classes. For j=2,...,b-1 first replace B's true conditional
batch-j reports by A's for this joint history/address law.
Given the history, at most Cn total diagnostic incidences are
distributed across all addresses. With d_j the diagnostic count
at an address and epsilon small, the list g^2 d_j≥epsilon has
size O(s/epsilon). Its hit probability is bounded by the joint
list inequality with denominator log(M^2 epsilon/(Cs)).
At light addresses the conditional product-law TV is ≤sqrt(2 epsilon).
For the estimates below, before this stage the total information
is o(log M), uniformly for fixed b; hence the replacement costs
at most sqrt(2 epsilon)+o(1). Future original kernels may be
retained using the shared address and reported history.

Then truncate the common batch-j report law to noisy all-low
on addresses whose U or V is heavy for high *support* counts.
Each side's heavy threshold is lambda_j=kappa L_{b-j}(M) for
the count multiplied by g^2. The support count for each side
sums to at most Cn over that coordinate, so each heavy list is
of size O(s/lambda_j). Its hit is bounded by the 1D list inequality
with denominator log(M lambda_j/(Cs)) ≥ (1/2)L_{b-j+1}(M)
as M tends to infinity for each fixed j. Indeed log lambda_j
equals L_{b-j+1}(M)+O(1), whereas
log(s/M)≤L_b(M)+O(1)=o(L_{b-j+1}(M)).
Deleting the heavy-address report kernels costs at most the
hit probability in each full experiment, without observing
the addresses as part of the actual strategy. On other addresses
the high report count obeys the sum of the two support counts
and the modified actual conditional KL to noisy all-low is
≤C lambda_j; on truncated addresses it is zero.
Thus the common resulting transcript obeys
I((U,V);T_j)≤C(s/M+sum_{i=2}^j lambda_i).
In particular the preceding information at stage j, divided
by L_{b-j+1}(M), is O_b(c+kappa)+o(1), since the largest
previous lambda term has precisely that scale (absent for j=2).
This proves the two side-heavy hit costs are O_b(c+kappa)+o(1)
at each nonterminal stage and validates the information induction.
For b=2 there are no such intermediate stages.

At the last batch use property (ii) again to bound the diagnostic
heavy list by O(s/epsilon). Conditional report TV on light addresses
is ≤sqrt(2 epsilon). Just before this last batch the information
is at most C(s/M+sum lambda_j)≤C_b(c+kappa)log M for large M.
The joint list denominator is of order log M, so terminal
heavy hit is O_b(c+kappa). Summing all modification errors by
TV triangle and preserving the budget/kernel at every step,
the full original TV is at most O_b(sqrt(epsilon)+c+kappa)+o(1).
Choose epsilon, kappa and c sufficiently small in terms of a,b;
the result is strictly below 2a, impossible for advantage a
under equal priors. The lower proof uses the symmetric IID high
noise subclass only. In particular p=0 both invalidates the KL
comparison and admits the cheap noiseless two-batch register.
