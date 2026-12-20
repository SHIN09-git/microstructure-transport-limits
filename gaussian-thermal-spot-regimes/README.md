# Gaussian spot-size regimes and the critical half-power memory edge

Author-checked research note; not peer reviewed. Normalize the Gaussian collocated response as Z=E(w)/κ with E(w)=exp(w²)erfc(w), w=√(bC)√s/√κ. The spot parameters here are in the analytic mode-weight model, not instrument settings.

## Small spots can fail while all sufficiently broad spots pass

Assume κ=k∞+∫(s+r)^{-1}g(r)dr with k∞>0, a nonzero continuous spectral density supported in a finite [a,A] with 0<a<A, whose Cauchy trace is continuous on both lips. Suppose κ on the upper lip is positive outside [a,A], and inside has the form R exp(−iθ) with 0<R≤K and 0≤θ≤π/3. Then the Gaussian response fails Stieltjes positivity for all sufficiently small b, but it passes for every b≥144 K/(Ca).

At a point where g(x)>0, Im(1/κ(−x+i0))>0, while E(w)→1 as b→0, proving the small-spot part. For the other direction, outside the band w is positive imaginary and gives the correct sign. Inside the band, w=i exp(iθ/2)|w|. Write E(w)=2exp(w²)−E(−w) and note that Re(−w)≥0. For Re z≥0 the integral E(z)=2/√π ∫₀∞ exp(−t²−2zt)dt gives |E(z)−1/(√π z)|≤1/|z|² by two integrations by parts, using ∫₀∞ |(exp(−t²))′′|dt≤2√π. Consequently E(w) differs from 1/(√π w) by at most 2 exp(−|w|²/2)+|w|^{-2}. Meanwhile the imaginary part of 1/(√π κ w) is at most −1/(3 R |w|). For |w|≥12 the remainder divided by R is <1/(6 R |w|), using monotonic decrease of 24u exp(−u²/2) for u≥12. The displayed bound on b ensures |w|≥12 throughout the memory band. At zero the function is bounded, and at infinity the previous [diffuse-memory argument](../gaussian-thermal-atomic-diffuse-memory/README.md) gives O(|s|^{-1/2}); the nonpositive imaginary trace therefore gives the positive Stieltjes representation. This criterion is one sufficient quantitative bound, not the exact spot-size threshold. The polynomial small-density example of the previous note meets its hypotheses.

## Equality in the local half-power criterion need not choose the same sign

Under the exact density c√r near zero from the [low-rate theorem](../gaussian-thermal-low-rate-exponent/README.md), let k₀=κ(0), t=πc/k₀, η=k₁/k₀, where

    k₁ = 2c/√r₁ − ∫_[r₁,∞) r^{−2} dμ(r).

The low part has exact term 2c√r₁−2c√s arctan(√r₁/√s), so, putting u=√s, κ/k₀=1−t u+η u²+O(u⁴). At the critical spot b=π³c²/(4Ck₀), the linear u coefficient of k₀ Z vanishes. Expanding E through third order gives the cubic coefficient

    t³(π/3−7/8) − tη/2.

Indeed write w=v[u+t u²/2+(3t²/8−η/2)u³]+O(u⁴), v=√(bC/k₀), and E=1−(2/√π)w+w²−4w³/(3√π)+O(w⁴); at equality (2/√π)v=t. All coefficients are real and u=i√x on the upper cut. Thus a positive cubic coefficient gives the correct sign near zero, while a negative one rules out Stieltjes. No assertion is made when the cubic coefficient itself vanishes. With c=1/100, r₁=1, k∞=1 and no tail, the coefficient is negative (η>0.019 and t<0.04). Adding a nonnegative continuous tail of total mass 1 on [2,3] instead makes k₁<0 and the coefficient positive. These examples distinguish the *local* sign; the second need not pass globally at that spot.

Replay: python3 check.py | cmp - replay.txt. The checker verifies rational margins and the symbolic cubic coefficient using polynomial arithmetic with the auxiliary quantity 1/L², L=2/√π.
