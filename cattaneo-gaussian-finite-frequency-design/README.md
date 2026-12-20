# A finite frequency schedule for Gaussian-spot thermal discrimination

Research note, author checked, not peer reviewed. The [Gaussian-spot wave separation](../cattaneo-gaussian-spot-structural-separation/README.md) is exact, but the distance to positive relaxation is exponentially small for a broad spot. Here we show **O(b) calibrated complex frequencies suffice** at exponentially small error for the same normalized parameter b. We also give a finite-dimensional positivity form for testing such a schedule and a simpler two-frequency result at sufficiently small b. The model is the collocated, circular Gaussian Fourier-mode average of homogeneous Cattaneo responses, not a transducer model or a claim about which actual instrument achieves the required precision.

## 1. How strongly to sample the band

Fix a compact positive-frequency subinterval away from zero. One can choose a smaller fixed imaginary segment centered at p_0=iω_0, plus a fixed surrounding complex disk of radius R, such that throughout the disk (operatorname{Re}p>-1/2), (operatorname{Im}p>0). Then for every a≥0, the imaginary part of p(p+1)+a is ((2operatorname{Re}p+1)operatorname{Im}p), bounded away from zero in a slightly smaller closed disk. Consequently the Gaussian transfer Z_b^G is uniformly bounded there independently of b≥1, by direct integration of its normalized nonnegative weights. For any passive F fitting one point p_0, its uniform bound on this disk follows from the positive two-quadrature measure norm at that point, as in the Gaussian-spot theorem.

Take n+1 equally spaced imaginary frequencies on a still smaller fixed segment |ω−ω_0|≤d, including the center (choose even n), with 2d/(R−d)<1. If a passive F fits all those points within δ≤1, the elementary Cauchy interpolation remainder and Lagrange bound give
```
sup_segment |Z_b^G−F| ≤ C_1^n δ + C_2 q^n,    q<1,
```
with fixed constants independent of b. This is the same elementary denominator/product estimate used in the [mixed-diffusion noise bound](../mixed-boundary-ddt-separated-mass-noise/README.md), now on a rotated and shifted segment. The continuum-band theorem bounds the left side below by c exp(−C b) for every passive F at large b, on this fixed segment. Therefore select even n a sufficiently large constant times b and δ≤c' exp(−C' b) with a sufficiently large C'. No passive fit to those finitely many complex points is then possible. Conversely, even measuring the entire original compact band cannot separate the models once δ exceeds the capping upper (C e^{-b/4}) from the preceding Gaussian theorem. Constants here are existence bounds, not optimal experimental schedules.

## 2. What a finite positivity certificate looks like

For any selected positive frequencies, order a complex data vector by pairs ((Re Z_i,-Im Z_i)). A real separating functional for the passive prediction cone can be written
```
L(Z)= Σ_i [u_i Re Z(iω_i) + v_i (−Im Z(iω_i))].
```
It is nonnegative on every passive Stieltjes predictor exactly when
```
Σ_i u_i ≥ 0,   
Σ_i (u_i t+v_i ω_i)/(t²+ω_i²) ≥ 0 for all t≥0.
```
Necessity follows from a pure real contact and a single positive relaxation at each t; sufficiency follows by positive integration. All denominators are positive, so the latter test is nonnegativity of an **explicit univariate polynomial on [0,∞)** after clearing denominators. The finite distance lower in §1 separates the Cattaneo data from the closure of the convex passive cone; standard finite-dimensional separation thus guarantees some such functional with the opposite sign on those ideal data. This gives a possible certificate form for a concrete design, not an explicit set of separator coefficients for all b. The previous [two-frequency statistic](../cattaneo-two-frequency-certificate/README.md) is a different elementary test that does not require finding a separator.

## 3. Two high frequencies detect a sufficiently tight Gaussian spot

For fixed finite b the Gaussian spectrum at high positive imaginary frequencies has its first terms
```
Z_b^G(p) = 1 + m_0/p − m_1/p² + m_2/p³ + O(p⁻⁴),
m_0=1/2,   m_1=1/8+1/(2b),   m_2=1/16+1/(4b).
```
The individual mode expansion has the same coefficients with 1/b replaced by a. Justify termwise averaging by splitting the exponential distribution at a≈|p|: on the low-a part expand the analytic binomial near 1, use finite exponential moments to dominate remainders, and bound the rest by its exponentially small mass times the uniform complex-mode bound (growing at most as C sqrt(|p|) there). Real coefficients and one further expansion order allow the real and imaginary remainder orders used in the statistic.

The two-frequency weighted-moment determinant from the collocated diagnostic, rescaled by a positive factor, tends for fixed frequency ratio 2 to
```
m_0 m_2−m_1² = (1−16/b²)/64.
```
Thus whenever b<4, two sufficiently high frequencies of ratio 2 already reject passive relaxation. When b>4 this particular high-frequency limit is positive; it is not a claim that every two-frequency test must fail at a broad spot. In combination with §1, it illustrates why the single-mode two-frequency rule does not transfer verbatim to a weighted spot average.

## Replay

With Python 3 and SymPy, run `python3 check.py | cmp - replay.txt`. It verifies the three expansion coefficients and the determinant cutoff by exact rational polynomial operations, together with the denominator-cleared finite cone certificate algebra. The finite schedule bound and continuum comparison are analytic, not a practical estimate for an optical setup.
