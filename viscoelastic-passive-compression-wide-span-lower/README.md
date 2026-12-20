# Worst-case number of passive modes across a broad viscoelastic time span

Author-checked research note; not peer reviewed. This complements [static-moment quadrature](../viscoelastic-static-moment-passive-reduction/README.md). It concerns approximating only the normalized slower part of a known passive relaxation response; the intrinsic contribution and relaxed constant may be retained separately.

For any probability rate measure Ω on positive rates, its relaxation mixture R(t)=∫exp(−rt)dΩ(r) admits a k-atom positive approximation with worst all-time error ≤1/(2k), independent of the rate spread. The Laplace–Carson mixture ∫s/(s+r)dΩ also differs uniformly on Re s≥0 by at most π/(4k). Conversely over sufficiently broad rate ranges this reciprocal-accuracy scale is necessary, even for a realizable scalar two-phase viscoelastic laminate family. For K well-separated slower rates, each of equal normalized mass, additive all-time tolerance 1/(64K) requires at least K/2 modes (rounding as usual). The rate ratio grows exponentially in K. This is not a lower bound demanding many modes for an individual narrow-band empirical material.

### Upper: use rate quantiles

Take the k midpoint quantiles of Ω with equal weights. Its cumulative distribution differs from that of Ω by at most 1/(2k), including at ties and atoms. For the decreasing real kernel exp(−r t), integration by parts bounds the error by the CDF error times the variation ≤1. The same argument for s/(s+r) uses total absolute variation of the complex kernel:

    ∫₀∞ |s|/|s+r|² dr ≤ ∫₀∞ |s|/(|s|²+r²) dr = π/2

when Re s≥0 and s≠0. Thus the same model stays positive and uniform in time and frequency. This gives an alternative to choosing Gaussian quadrature when the spectral span is very large.

### Lower: widely separated observed decay windows

Fix R=4096 and K rates r_j=r₀ R^j. Take total mass one, equal per rate, and consider observed differences between t^-_j=1/(2r_j) and t^+_j=2/r_j. On the true model each difference is at least (e^{-1/2}−e^{-2})/K > 1/(4K). In a candidate passive k-mode model, mark the window j nearest to a given candidate rate on the logarithmic scale if its ratio to r_j lies between R^{-1/2} and R^{1/2}, resolving ties by one mark. Each candidate rate marks at most one window.

For all unmarked windows of that rate the sum of its responses is bounded by
     
    [ (3/2)+2 ]/[√R(1−1/R)] < 1/16.

Indeed for small ratio y=r/r_j use e^{-y/2}−e^{-2y}≤(3/2)y and sum a geometric progression from R^{-1/2}; for large ratio use e^{-y/2}≤2/y and do the same. This bound also applies to the common set of windows not marked by any candidate rate. A candidate within η of the true curve everywhere has summed positive mass ≤1+2η, by comparing t=0 and infinity even if a constant offset is also fitted. Thus the summed candidate response on the unmarked windows is ≤(1+2η)/16. If k<K/2, the true summed response there exceeds 1/8, while observation differences can change it by at most 2ηK≤1/32 at the claimed tolerance. These inequalities are incompatible. This lower argument allows arbitrary nonnegative rates and weights in the approximant; signed-mode fits belong to a different class.

### Realization by constituent-compatible composites

In the common-rate equal-relaxed-modulus two-phase scalar class, the elementary series laminate generates a single strictly positive slower mass at rate r/(1+t a+(1−t)b), for any contrast parameter t∈(0,1), provided the two positive amplitudes a,b differ. Choose those endpoints broad enough to place all K rates in this open interval. Stack the tuned series blocks tangentially as in the [directional spectral budget](../viscoelastic-fixed-volume-directional-spectral-budget/README.md). Weight the blocks so their slower masses are equal, choosing the common mass small enough to meet any prescribed phase fraction strictly between 0 and 1, then fill leftover fractions with pure phases. The result has exactly the specified normalized slower spectrum, after retaining its common intrinsic and relaxed parts. This is a homogenization-limit realization and the accuracy is relative to the total slower mass, which may be small.

Replay: python3 check.py | cmp - replay.txt.
