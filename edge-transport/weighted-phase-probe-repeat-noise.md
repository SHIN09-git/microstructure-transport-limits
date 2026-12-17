# Unbiased weighted phase probes with unknown, locally varying independent label errors
Research addendum, not peer reviewed. Extends [the exact-label weighted phase-probe estimator](weighted-phase-probe-prediction.md). Unpaired single noisy readings at near-coincident coordinates break the original dyadic variance cancellation. If one can take independent repeated readings at the *same prescribed coordinate*, the following calibration-by-agreement restores unbiasedness and finite variance without knowing the local error probability. This is an idealized repeated-query theorem, not an instrument model verified on data.

Assume an unknown fixed binary phase field f=±1 of finite perimeter. Each raw query at x, conditional on the prescribed x and f, returns f(x) with probability 1−p(x) and −f(x) with probability p(x), with a known uniform upper bound p(x)≤p₀<1/2. All readings, including separate occurrences at an identical point and readings used only for local calibration, are conditionally independent. Local probabilities may vary arbitrarily across coordinates and need not be supplied. Position itself is exact. No persistent flip, correlated drift, aggregation over a spot, localization error, or unrestricted adversarial noise is covered.

## 1. Exact local calibration without a ground-truth label

At dyadic level j use a majority vote of the smallest odd number m_j with
    m_j ≥ 2(j+5)/(1−2p₀)^2 .
Let p_m be the conditional probability this majority is wrong at the queried point and set d=2p_m(1−p_m). Hoeffding's binomial bound gives p_m≤exp(−m_j(1−2p₀)^2/2)≤2^(-j-5) and d≤2^(-j-4). The latter d is exactly the probability that two independent majority votes at this same x disagree, without ever knowing f(x).

Draw one majority M separately. Then repeatedly draw new pairs of majority votes at x until the first pair agrees. Let T be the number of consecutive disagreeing pairs before this first agreement. Thus Pr(T≥r|x,f)=d^r; T is finite almost surely and the expected number of pairs is 1/(1−d). Put
    b_r=binom(2r,r)/2^r,    S=∑_{r=0}^T b_r,     Z=M S .
This auxiliary random nonnegative scale is independent of M conditional on x and f. By the binomial series and 0≤2d<1,
    E[S|x,f] = ∑_{r≥0} b_r d^r = (1−2d)^(-1/2) = (1−2p_m)^(-1).
Since E[M|x,f]=(1−2p_m)f(x), we obtain the exact local identity E[Z|x,f]=f(x). There is no estimation error or plugin of an estimated p(x) in this identity.

Because b_r≤2^r, E(S−1)≤2d/(1−2d), and for every integer t≥1, (∑_{r=1}^t b_r)^2≤4^{t+1}. With the geometric T tail,
    E[(S−1)^2|x,f] ≤ 16d/(1−4d).
For d≤1/16 these estimates give E[S²|x,f]−1≤32d≤64p_m. As M²=1 and E Z=f, the local estimator has conditional variance at most 64p_m. It uses exactly m_j times (one majority + twice the number of attempted pairs) raw reads. Its conditional mean cost is at most (47/15)m_j.

## 2. Reinstatement of the dyadic cancellation

In each word of k=n+2 symbols in the underlying estimator, replace the exact sign by one independent Z draw at that coordinate and multiply these k values. At any fixed words and origin, each product is unbiased. Draw independent raw streams for *different occurrences*, including coincident points if they occur more than once inside a word. Use the paired words with the same origin and the same suffix-collapse h_i→0 as in the previous note; do not replace that pairing by independent origins. For clarity one can make the two words' calibration randomness mutually independent conditional on the shared spatial data.

The conditional second moment of one product is ≤(1+64p^*_j)^k, where p^*_j=2^(-j-5) bounds every local majority error. Its conditional variance is therefore ≤C_k p^*_j by the mean-value theorem on [0,1/32], since the conditional mean squared equals one. Denoting exact words W,W⁰ and their noisy-but-unbiased products W̃,W̃⁰, we have
    E[(W̃−W̃⁰)^2 | h,x,f] ≤ (W−W⁰)^2 + 2C_k p^*_j .
The first term still has mean O(k Per(χ)2⁻ʲ) when drawn with the same-anchor dyadic proposal, by the BV translation difference in the exact-label note. The second term has mean O(k-dependent 2⁻ʲ) independently of actual material roughness. Kernel importance ratios are unchanged and bounded by C_n(j+1)^n as there. Thus the new weighted increment has mean m_{n,j}−m_{n,j−1} and second moment bounded by
    C'_n (1+Per(χ)) (j+1)^(2n) 2⁻ʲ .
The level-0 term also has finite second moment by the local estimator's finite second moment and finite word length. Choosing J with mass π_j=(1−ρ)ρ^j, ρ=2^-1/2, and dividing by π_J gives an unbiased untruncated spectral moment with finite variance, because the sum of conditional second moments divided by π_j converges. Notice that the confidence interval applies to the same spectral observable and finite fixed-contrast prediction as before, not a new spectral representation.

At most 2k local estimates occur in one sampled increment. Since E J=√2+1<5/2, m_j≤2(j+5)/(1−2p₀)^2+2 gives a bound on the expected raw reads per moment draw:
    2k·(47/15)·[15/(1−2p₀)^2+2].
The exact-label theorem's deterministic number of raw reads is replaced here by a finite *expected* number; the level and calibration streak have unbounded but geometrically decaying tails. For p₀=1/5 and k=8 this bound is below 2190 raw reads for one moment draw, not a full error/confidence sample budget. Confidence still needs repetition controlled by the overall variance constant and target tolerance; it can be expensive. If the uniform gap to p₀=1/2 is lost, the assumption may allow fair coin outputs independent of the phase (no identification).

The self-normalizing series is an elementary positive power-series randomization; no originality claim is made for power series, repeated voting, or unbiased Monte Carlo in general. The specific combination is to restore exact phase-projection moments under unknown local independent label error using only same-site agreement, without carrying a full word table or assuming the absolute local error rate is provided. A finite analytic toy companion verifies reciprocal calibration and second-moment bounds for rational majority probabilities. It is not a validation of noise independence on an actual sensor.
