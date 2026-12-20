# Contact order sets distinct finite-size exponents for first-trigger collapse

Analytic note, author self-check. [Roy and Ray](https://arxiv.org/html/1412.1211) numerically reported about one third for an aligned force-controlled bundle with a critical quadratic lower-edge load curve. Nonparabolic load curves also arise in the literature on [distributions of all bursts](https://doi.org/10.3389/fphy.2019.00201); that is a different observable. This note extends the [near-critical loading-device proof](../fiber-critical-frame-window/README.md) to arbitrary finite order of first contact. The higher-order examples below are intentionally tuned ideal laws, not claims that engineered composites realize them.

## Assumptions and main result

Let the raw strain CDF G be continuous, supported on [a,b] with 0<a<b, and smooth from the right near a. Use the same geometric spring law and independent offsets bounded by B/√N, distributed as b_max times an independent uniform divided by √N as in the preceding note. Set M=a G'(a)>1. The dimensionless loading device has m_N=1+κ_N. Assume for x↓0
     
     G(a M/(M−x)) = x+γ x^p+O(x^(p+1)),       p≥2 integer, γ>0,
     
with sufficient one-sided smoothness C^(p+1) for the differentiated expansion; and require no later arrest barrier:
     
     G(t)>M(1−a/t) for every a<t≤b .
     
With θ=(p−1)/(2p−1), let m_N=M+O(N^(−θ)), with a fixed bound on the implicit constant. Then
     
     Pr(first burst breaks all N fibers) = Θ(N^(−θ)).
     
Constants may depend on the law, p, the bounded device offset and the bounded geometric offset. The intermediate burst scale is N^(2θ). This yields 1/3 for p=2, 2/5 for p=3, 3/7 for p=4. A later deterministic recovery above the original load instead blocks first-trigger full collapse with exponentially high probability; a local edge expansion alone is not enough.

## Explicit distributions at every order

Choose any x_b in (0,1), put b=aM/(M−x_b), let x(t)=M(1−a/t), and define on [a,b]
     
     G(t)=x(t)+(1−x_b)[x(t)/x_b]^p .
     
It is a strictly increasing CDF on the interior, with G(a)=0, G(b)=1 and a G'(a)=M. The difference from the machine's arrest boundary is a positive multiple of x^p for every t>a. This construction does not assume a distribution family with an unknown optimum; each law is explicit. Its higher contact is fragile to a lower-order, fixed perturbation of G.

## Proof with the required changes from the quadratic case

The deterministic comparison of actual misaligned force/thresholds to aligned cutoffs is unchanged: the threshold shift is O(1/N), and after i=O(N) removals the equilibrium is T m_N/(m_N−i/N)+O(i/N²) locally, T the actual first threshold. Use the probability integral transform for raw strains. For the upper count comparison condition on the minimum raw probability u≤3 log N/N; then T=G^−1(u)+O(1/N). For the lower, exactly the seed construction in the quadratic proof works because G has strictly positive continuous density at a: finitely many low raw strengths and sufficiently small offsets seed the first burst with uniformly positive probability, and one extra sufficient raw count initializes a unit queue after the cluster. The remaining raw probabilities are independent uniforms on the truncated interval. Deterministic O(1/N) cutoff shifts only modify a bounded initial cell mass and/or the fixed seed requirements. Cutoff derivatives are computed from G(t_min m_N/(m_N−x)) for upper counts and G(a m_N/(m_N−x)) for lower counts; an additive O(1/N) bound in probability can be chosen uniformly for all relevant indices, preserving these derivatives. In the lower comparison we choose the negative shift to be a sufficient raw cutoff, rather than imposing any extra distributional assumption about offsets.

Write n_*=N^(2θ). On the first S n_* indices (any fixed S), x=i/N=O(N^(−1/(2p−1))). The Poisson cell means are 1+O(N^(−θ)) with total variation O(N^(−θ)): the base cutoff derivative is 1+pγ x^(p−1)+O(x^p), and its second derivative is O(x^(p−2)); perturbing m_N by O(N^(−θ)) and the start a by O(log N/N) perturbs the first two derivatives by that order uniformly. Conditional uniform normalization after the minimum or finite seed changes means by a factor 1+O(log N/N). Thus the quadratic proof's most important bounds use (N^{-	heta}) and (n_*) in place of (N^{-1/3}) and (N^{2/3}). Its upper comparison with a nearly critical Poisson branching process applies for n_* steps and gives O(N^(−θ)). Its lower unit-mean walk hitting level of order N^θ in O(n_*) steps has probability Ω(N^(−θ)); the likelihood cost relative to independent true cell means stays O(1), since n_*(N^(−θ))²=1 and the queue bound N^θ times variation O(N^(−θ)) is bounded.

**Multinomial step for arbitrary p.** The short Taylor estimate with n p_cell³ would not suffice when the early cell mass p_cell is larger than N^(−1/3). Instead, for total K and v=K/n use the monotone Riemann-sum comparison
     
     ∑_(r=0)^(K−1) log(1−r/n) = n∫₀ᵛ log(1−s) ds + O(|log(1−v)|).
     
Thus the log of the binomial-to-Poisson occupancy likelihood ratio is
     
     n[(1−v)log((1−p_cell)/(1−v))+p_cell−v]+O(|log(1−v)|).
     
At K=np_cell+O(N^θ), the leading term is O((K−np_cell)²/n)=O(N^(2θ−1)) by its zero value and zero first derivative at v=p_cell; the remainder is o(1). The ratio is bounded above at all K by its maximum near np_cell, as follows from the adjacent ratio (1−K/n)/(1−p_cell). This proves the needed transfer even for p>2. Near the constructed queue event K differs from that mean by O(N^θ), since n_* N^(−θ)=N^θ.

**Late survival and no re-entry.** Start from achieved headroom of order A N^θ at index i₀∼S n_* with S large. The local cutoff derivative is then at least 1+c S^(p−1)N^(−θ) and remains so up to a fixed small positive fraction of N, by the differentiated expansion and the bounded frame perturbation. Conditional on the early count, the residual-sample factor after dividing by the unobserved mass differs from 1 by O(N^(θ−1))=o(N^(−θ)). Exactly as before, on a dyadic block of future j comparable to r, the counting martingale's maximal variance is O(r), while the negative excursion needed to arrest is at least c[A N^θ+S^(p−1)r/N^θ]. Summing the dyadic bound gives ≤C/(A S^(p−1)); take A large. Thus with a fixed conditional probability this first burst reaches a small positive fraction of N. Finally the strict deterministic gap G(t)>M(1−a/t) on each compact interval away from a implies its surviving-force-plus-device curve stays below the initial force. Empirical CDF concentration, vanishing device perturbation, and bounded geometry correction make subsequent arrest exponentially unlikely. This completes the lower bound.

If the alternative G(t*)<M(1−a/t*) holds for some fixed a<t*<b instead, the deterministic surviving-force-plus-device level there exceeds its initial value by a positive margin. Exponential concentration makes this also true in the finite model except with exponentially small probability. There are surviving thresholds beyond t* with exponentially high probability, and the first avalanche cannot cross t* at its fixed total device displacement: after removal of all actual thresholds below t*, equilibrium is still before t*. Hence probability of first-trigger full collapse is O(exp(−cN)) in this case, regardless of the same local expansion.

## Replay

`OPENBLAS_NUM_THREADS=1 python3 check.py | cmp - replay.txt` (NumPy 2.3.5) checks exact rational identities for the constructed laws and illustrates finite-N aligned trials using exact conditional order-statistic mechanics up to floating rounding. The finite samples are not estimates of an asymptotic coefficient, and no part is an experimental fracture test.
