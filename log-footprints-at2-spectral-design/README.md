# Logarithmically many footprint widths remove blind spatial frequencies

Research note, author checked, not peer reviewed. The [near-parallel free-side strip model](../finite-footprint-planar-at2-pin/README.md) measures the registered one-dimensional AT2 energy scan E after a moving average over effective width b=L sinθ, up to a uniform O(sin²θ) static-model correction. A single commensurate width has exact blind frequencies in that limiting observable. Here the data are full registered readout curves at several widths, not one scalar per width. We optimize a Fourier conditioning criterion for this model; no apparatus performance or full nonlinear fracture inference is claimed.

For any target highest Fourier index N≥2, O(log N) widths b_j∈[1,2] suffice so that their joint measurement separates all modes of orders 1,…,N with inverse amplification at most proportional to the order itself. This number of widths is also necessary in order, for any fixed positive conditioning constant in the averaged channel norm. One can sample widths uniformly with constant success probability and verify a realized design by its finitely many multipliers.

## 1. Transfer multiplier and family of well-conditioned widths

For the limiting readout
```
(A_b E)(s)= b^(-1) ∫_0^b E(s+r)dr,
```
the multiplier for index k≠0 is m_k(b)=(exp(2π i k b)−1)/(2π i k b), of absolute value |sin(π k b)|/(π |k| b). The zero mode is unchanged. Use m widths with normalized joint data norm `(mean_j ∥data_j∥₂²)^(1/2)`. The squared singular value on each mode is
```
σ_k² = m^(-1) Σ_j |m_k(b_j)|².
```
For independent uniform b_j on [1,2] and fixed integer k≠0, the variables X_j=1_{sin²(π k b_j)≥1/2} are independent fair Bernoulli, because the fractional part of k times a uniform interval of length one is uniform. If at least m/4 are 1, then k²σ_k²≥1/(32π²), using b_j≤2. The probability of failure is at most `(2^(1/4)·3/4)^m`: apply Markov's inequality to 2^(−ΣX_j) and use E 2^(−X_j)=3/4. A union bound over k=1,…,N proves there are satisfactory designs with m=O(log N); a rounded logarithmic choice also makes failure polynomially small in N. They always obey k²σ_k²≤1/π². Filtering for the explicit finite multiplier condition avoids having to treat the random draw as a proven design.

## 2. Why a fixed number cannot do this uniformly

Suppose some m widths obey k²σ_k²≥κ>0 for every 1≤k≤N, with κ fixed independently of N. Take an integer Q>κ^(-1/2). The Q^m axis-parallel half-open boxes of side 1/Q in the m-dimensional unit cube cannot hold the Q^m+1 fractional vectors
```
(n b_1 mod 1, …, n b_m mod 1),   n=0,…,Q^m
```
in distinct boxes. Their difference supplies 1≤k≤Q^m so every k b_j lies within 1/Q of an integer. Using b_j≥1 and |sin(πx)|≤π dist(x,Z) gives k²σ_k²≤Q^(-2)<κ. Hence N<Q^m and m>log_Q N. This is a condition-number requirement, not a count needed to identify a fixed noiseless analytic profile: a single incommensurate width may be injective without such a uniform conditioning guarantee.

## 3. Noise, finite-angle correction, and exact scope

Assume a bound R on the H^s norm of the target periodic **energy scan** E, with s>0 for the L² model, and each measured full curve has L² error ≤δ. With a design passing §1, use modewise least squares in the m channels for |k|≤N and set the other modes to zero. The Fourier singular value bound, Parseval, and the tail estimate give
```
∥E_rec−E∥₂ ≤ C [N δ + R N^(−s)].
```
Thus at fixed R and small δ, selecting N on the usual balancing scale gives order δ^(s/(s+1)). For the real finite-angle **mathematical strip** data at one small q=sinθ with L_j=b_j/q, add Cq² to δ by the preceding model comparison (uniform sup bound implies L² bound on the period). This is a stable recovery of the energy scan under a stated function prior; a separate inverse step is needed to recover a, and that step may need independent length calibration.

For the ideal averaging model, no selection of widths in [1,2], however numerous, can improve this worst-case deterministic noise exponent over generic H^s targets: choose E differing by a harmonic of amplitude comparable to R k^(−s), k on the balance scale, so every width's difference is at most C R k^(−s−1). Identical midpoint data then fit both profiles at that error budget. The example may be placed near a positive constant with a fixed margin. This lower bound is not an assertion that all such target pairs are attainable with a particular material prior, nor that extra finite-angle effects themselves contain no information.

## Replay

Run `python3 check.py | cmp - replay.txt`. It checks the rational Markov base comparison, exact indistinguishability-box witnesses over fully rational widths, and the noise exponent balance. The design is theorem-level, not a fit to scanned specimens.
