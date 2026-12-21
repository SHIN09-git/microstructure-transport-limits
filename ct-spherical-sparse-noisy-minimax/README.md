# The sparse noisy sphere-readout rate is minimax sharp before the catalog is exhausted

Research stage, author-side proof. The [exact weighted-walk estimator](../ct-spherical-sparse-noisy-walk-readout/README.md) predicts directional continuum diffusivity from q noisy occupancy bits with error O(f_*/sqrt(q g²)). For **fixed lower inclusion diffusivity** kappa<1 in a quantitatively dilute separated registered catalog, this rate is also necessary when 1≤qg²≤cM, with M candidate sites and f_* their total possible volume fraction. The lower holds even in the smaller subclass of fresh independent symmetric flips with known gap g, for arbitrary randomized adaptive queries. It does not assume the true occupied count is supplied or prove an inverse problem for unregistered particle geometry. Constants are for fixed phase contrast, background cell and dilute margin.

## 1. A uniform signed effect from changing one occupancy

Use the standard corrector energy at unit load e. Assume the quantitative catalog dilution is strong enough that the corrector field in the entire ball at **any vacant site**, for every occupied subset, obeys |grad U_old−e|≤1/2. This suffices and follows from the same known separation/Green majorant, with its constant enlarged to also cover exterior gradient evaluation: the full isolated density system has uniform size by its row-sum contraction, a mean-zero density on any occupied sphere gives O(epsilon³ dist^-3) gradient at a vacant candidate ball, and summing the displacement majorant gives at most 1/2 by choosing the sufficient dilute radius. No claim is made this condition holds near packing.

Putting a low-diffusivity sphere at that vacant site and using the old corrector in the new energy gives
```
K_old,ee−K_new,ee >= (1−kappa)/V * integral_over_new_ball |grad U_old|²
                    >= (1−kappa) volume(ball)/(4V).
```
The inequality follows directly from minimizing the new energy; at kappa=0 restriction to the remaining conducting pore is admissible. The same holds along arbitrary sequences of new fillings. Thus a group of m same-label sites has a guaranteed signed effect at least c m f_*/M even when all other labels are fixed. There is no reliance on pair independence, a fitted model or dropping collective reflections.

## 2. Hard correlated occupancy groups, independent raw flip noise

Let Q=qg²≥1 and split the catalog into L comparable to a sufficiently large constant times Q disjoint groups of sizes floor(M/L) or ceil(M/L), possible in the asserted range cM. Within each group all occupancy bits equal one independent fair hidden sign. Queries may address any catalog site, so each observation informs at most one hidden sign. Fix the private random coins of the algorithm; conditional on the transcript, adaptively chosen positions are fixed by the previous observations, so the likelihood factors across groups. With fresh binary symmetric flips p=(1−g)/2, total information about the L signs is at most C qg²: each bit contributes at most log 2−H(p)≤g² log 2 regardless of its input distribution (expand the Bernoulli divergence in even powers of g). This is the expected posterior KL relative to the fair product prior.

By posterior independence and KL additivity, the expected number of groups whose posterior Bernoulli parameter exits [1/4,3/4] is O(qg²). Choose the constant in L large enough that with high probability at least L/2 are within the interval. Conditional on the transcript, each such posterior factor can be independently represented as a fair bit with probability 1/2, otherwise a suitable biased sign. Expose those selectors and all non-fair signs; with high probability at least cL independent fair signs remain. Each changes the response monotonically by at least a=c f_*/L, irrespective of the unresolved labels of the other groups.

For n independent fair bits under that conditioning, the configurations whose response lies in an interval of width s intersect any maximal monotone Boolean chain at most 1+floor(s/a) times. Average over random maximal chains and bound the largest layer to obtain probability at most C(1+s/a)/sqrt(n). For s a small fixed constant times f_*/sqrt(L), this is bounded away from the desired success 3/4; the discarded low-probability transcripts/selectors can be made a sufficiently small addition. Hence any fixed estimator fails at this scale on some catalog occupancy. Averaging over internal algorithm coins preserves the lower bound (they were fixed only for likelihood factorization). This gives the matching order f_*/sqrt(qg²) without assuming queries are nonadaptive.

Near or beyond the full catalog-scale budget, exact occupancy recovery and noise repeated reads create another regime not treated here. The lower's occupancy prior intentionally varies the true volume fraction; it does not apply if the exact particle count is free side information.

Run `python3 check.py | cmp - replay.txt` and `sha256sum -c SHA256SUMS`. The replay checks exact posterior factorization for an adaptive toy and the monotone interval chain inequality on small finite examples; the minimax rate proof is analytic.
