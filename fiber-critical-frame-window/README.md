# A rigorous first-collapse window for a near-critical loading device

Author self-check, a model theorem rather than an engineering load limit. [Roy and Ray (2015); original preprint, numerical subsection and Fig. 3](https://arxiv.org/html/1412.1211) reported an exponent near one third for weakest-fiber-triggered complete collapse in the aligned force-controlled bundle at critical uniform threshold widths. We do not claim that exponent as new. The theorem below gives two-sided order bounds across the whole N^(−1/3) device-stiffness window, including bounded rescaled structural disorder, for the [finite loading-device bundle](../fiber-elastic-device-first-trigger/README.md). It does not derive a limiting constant or the brittle phase boundary of [Allan, Danku and Kun (2026)](https://doi.org/10.1103/q77t-gl9f).

## Statement

Take i.i.d. uniform strain thresholds on [a,a+w], with 0<w<a. Use the same geometric spring force and rigid plates. Set M=a/w>1 and normalized device stiffness
     
     κ_N = M−1+ζ_N N^(−1/3),       |ζ_N|≤Z.
     
For fixed Z and all large N assume independent offsets X_j=b_max U_j/√N with U_j uniform on [0,1] and 0≤b_max≤B for a fixed B. Then, with constants depending on a,w,B,Z but not on the chosen ζ_N or b_max,
     
     c N^(−1/3) ≤ Pr(B_N=N) ≤ C N^(−1/3).
     
The initial burst is the only burst counted. The width N^(−1/3) refers to the offset of normalized test-machine stiffness from its critical value, not the geometric-disorder scaling (offsets per fiber are already O(N^(−1/2))).

## 1. Transfer to raw threshold counts

Use units of K for per-fiber force; write uniformly over bounded elongations
     
     τ_j = e_j + O(N⁻¹),       τ_j ≥ e_j,
     f(t,X_j)/K = t+O(N⁻¹),     f'_t(t,X_j)/K = 1+O(N⁻¹).
     
These follow by Taylor expansion in X_j², bounded by B²/N. Let T be the actual first critical elongation, u minimum of the aligned raw uniforms U*_j=(e_j−a)/w, and m_N=1+κ_N. After hypothetically deleting the first i fibers in actual threshold order, fixed total device displacement requires the balance from the preceding note. Uniformly for i≤c₀N, with c₀ fixed small, its solution is
     
     t_i = T + Ti/(Nm_N−i)+O(i/N²).
     
The estimate uses the removed force evaluated at T and a surviving slope of N m_N−i+O(1). Include the device term in that slope. Monotonicity and a bounded-elongation interval around T give the required compared solution there. These deterministic bounds use no assumption about which fibers are removed.

For an upper comparison, every remaining fiber broken by t_i must have raw strain at most t_i, while T≤a+wu+C/N. Conditional on the raw minimum u, whose unique raw fiber is separated only for counting, the N−1 others are independent uniform on [u,1] in raw coordinates. The existing raw-minimum point can contribute at most one to each count whether or not it is the first actual break. Thus survival through i requires at least i other raw uniforms below a transformed cutoff of the form
     
     p_i^+ = [(a/w+u)/(1−u)] i/(Nm_N−i) + C'/N.
     
The cutoffs are in the conditional uniform coordinate, and C' uniformly absorbs the O(N⁻¹) terms when u≤3 log N/N. The complement of that event has probability at most N⁻³.

For a lower comparison, choose a fixed seed size s₀, eventually large relative to the bounded geometry error. With probability bounded below uniformly N, exactly s₀ raw uniforms lie in a small [0,α/N], the rest exceed C₀/N, and all s₀ selected offsets are small enough that their true critical elongations are at most a+a/(4M N). To obtain this, pick α>0 sufficiently small and use a fixed event U_j≤u₀>0 determined by B. The limiting binomial cell probability with the gap (α,C₀) is positive. Choose C₀ larger than the selected threshold band in raw coordinates. Then the first actual fiber lies among the seeds, and the first displacement after one removal is at least a+a/(2M N) for large N; hence all seeds are removed in that burst. Afterwards T≥a and the transfer lower bound, allowing for τ_j−e_j, gives the sufficient raw cutoff
     
     h_i = M i/(Nm_N−i) − C''/N .
     
If at least i+1 raw thresholds (including seeds) lie below h_i, there is another actual threshold below t_i. Choose s₀ sufficiently large that h_(s₀)>C₀/N by at least 1/N for all large N; additionally require exactly one nonseed raw uniform in (C₀/N,h_(s₀)]. This has conditional probability bounded below. The remaining raw uniforms are independent beyond h_(s₀). The sufficient count starts at capacity one after the seeds; use the subsequent cutoffs h_i in those truncated conditional coordinates. The seed event may favor some configurations, but conditional on it those remaining raw uniforms have exactly the stated sampling distribution.

## 2. The early probability, upper and lower

Both comparisons give increasing count cutoffs over i=O(N^(2/3)), whose cell widths times the remaining particle count are nondecreasing and equal to 1+O(N^(−1/3)), uniformly in u for the upper comparison and in the admitted seed conditioning for the lower. In the upper comparison an extra initial cell of width C'/N contributes a bounded expected number of queue seeds. In the lower there is exactly the count seed described above. To see the cell means, differentiate the cutoff term c i/(N m_N−i), use c=M+O(log N/N) or M, and normalize the truncation by its 1+O(log N/N) factor.

We can compare the multinomial occupancy vector on these early cells with independent Poisson counts with the same means. Conditional on its total K, the two vectors have the same law. For n trials and total cell mass p=O(N^(−1/3)), their likelihood ratio is
     
     R(K) = (n)_K/n^K · (1−p)^(n−K) e^(np).
     
It is uniformly bounded above: its ratio between consecutive K is (1−K/n)/(1−p), so maximize near np. At K=np+O(N^(1/3)) it is also bounded below by a positive constant, by Taylor expansion of the logarithms (the residual of order n p³ is bounded). This is a bounded-likelihood comparison on the rare event, not just convergence in distribution.

For the upper bound, dominate the early independent Poisson offspring by a common mean 1+C N^(−1/3), and test survival for k=⌊N^(2/3)⌋ steps. A Poisson Galton–Watson tree with mean in this near-critical interval has tail at k bounded by C(k^(−1/2)+N^(−1/3)): its finite total-progeny probabilities are at most C j^(−3/2) by the cyclic lemma and Poisson mass bound, and its infinite survival probability is O(N^(−1/3)) by the extinction equation. For an independent random number of initial seeds Q with bounded second moment, the same upper order holds for their sum of progenies: conditional on Q=b, if the sum exceeds k then some tree has size at least k/b, giving C[b^(3/2)/sqrt(k)+b N^(−1/3)]. The comparison here uses a Poisson initial count plus one with bounded second moment. The likelihood comparison and the omitted raw-minimum event prove the required upper bound.

For a lower bound, in the truncated count model after seeds, let L=⌈A N^(1/3)⌉ with A a fixed large constant and use independent Pois(1) as the reference. The queue walk starting at one with steps Pois(1)−1 reaches L before extinction with probability of order 1/L, and does so by C₁L² with probability ≥c/L. Here are elementary justifications. Stop at 0 or at/above L; the walk cannot skip the lower endpoint, and the upper overshoot has bounded conditional first and second moments uniformly in L by the ratio of consecutive Poisson masses. Apply optional stopping to the walk and to its square minus time to get P(upper hit) in [1/(L+C),1/L] and expected exit time O(L). Stopping is justified by the geometric exit-time tail for each fixed L (L consecutive zero-offspring events force exit) and the bounded overshoot moments. Markov's inequality at a sufficiently large multiple of L² gives the time claim. The overshoot exceeds L with probability negligible relative to 1/L. After the upper hit, the independent centered walk has a fixed positive probability to fluctuate by at most L/2 for a further 2C₁L² steps, by the finite-variance invariance principle and the positive Brownian probability to stay inside that band. Taking i₀=⌈2C₁L²⌉ plus the constant seed index, we have probability ≥c/L of a queue surviving through i₀, never above 3L, and ending with between L/2 and 3L.

Transfer this event to the true Poisson cell means μ_i. Its log-likelihood relative to unit means is −∑I(μ_i)+∑(Z_i−1)log μ_i, I(μ)=μ−1−log μ. The first sum is bounded on i₀=O(N^(2/3)); the second is bounded in absolute value by summation by parts since the queue is O(L) and log μ_i has sup norm and total variation O(N^(−1/3)). The final total differs from its mean by O(N^(1/3)), so the multinomial likelihood is also bounded below. Thus with probability at least c N^(−1/3) the lower count process reaches i₀ with queue headroom Θ(N^(1/3)).

## 3. The late probability conditional on that headroom

Condition on the attained cumulative count K₀ at the early cutoff. Future uniforms remain independent on the unobserved interval. Their conditional mean arrivals across the next j indices exceeds j+γ S j/N^(1/3) for j≤c₀N−i₀, where i₀∼ S N^(2/3) and S can be made large by increasing A. Indeed, the derivative of the raw cutoff, times N, is M m_N/(m_N−i/N)², which is increasing and already exceeds 1+γ S N^(−1/3) at i₀ when S≫Z. The remaining-sample factor relative to N differs from one by O(N^(−2/3)) after normalizing the unobserved interval, because K₀ is within O(N^(1/3)) of its early mean. There is also a fixed upper bound C on the mean arrivals per index up to c₀N.

For n remaining independent uniforms let Z(t) count arrivals by conditional uniform time t. The centered process [Z(t)−nt]/(1−t) is a martingale, with second moment nt/(1−t). On a dyadic block j∈[r,2r], a stop needs a negative excursion of size at least c A N^(1/3)+γ S r/N^(1/3), from the initial headroom and positive drift. Doob's inequality through the upper endpoint of the block bounds this probability by C r/[A N^(1/3)+γ S r/N^(1/3)]². The constant is uniform since cutoffs stay bounded away from 1. Summing dyadic r gives ≤C/(AS) (split at r of order A N^(2/3)/S). Take A large so this is less than 1/2. Reaching c₀N therefore retains the same lower order.

Finally away from a the aligned pre-break force-plus-device curve at the limiting stiffness κ=M−1 lies strictly below its initial value: for a≤t≤a+w its difference is −(t−a)²/w. Uniform concentration of the raw empirical CDF, the O(N⁻¹) geometry shifts and κ_N→κ imply no arrest beyond c₀N except with exponentially small probability: first choose a fixed τ>a below the c₀N-th threshold with high probability, then use the positive deterministic gap for all later thresholds. This exceptional probability is negligible compared with the lower scale N^(−1/3). This completes the two-sided estimate.

## Replay

The accompanying checker evaluates synthetic, seeded fiber trials with the true force law, and checks the exact scaled drift identity for the aligned conditional-count boundary. Run `OPENBLAS_NUM_THREADS=1 python3 check.py | cmp - replay.txt` (NumPy 2.3.5). Finite-size point estimates illustrate the order only; they are not the proof, do not resolve a leading constant, and are not measurements.
