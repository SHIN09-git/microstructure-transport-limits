# The shrinking time gap costs exponential signal accuracy in mixed-boundary diffusion

Research note, author checked, not peer reviewed. For the [ideal planar mixed-boundary DDT model](../mixed-boundary-ddt-factor-four/README.md), support [a,b] with b<4a separates the upper effective time band and makes the blocking conductance weight unique. The [algebraic stability note](../mixed-boundary-ddt-separated-mass-noise/README.md) gave a nonoptimized exponent for fixed gap. We show its **correct scaling as the gap closes**, up to constant factors in the exponent, uniformly over bounded total physical weights without a density cap.

Fix a>0, low-frequency window [0,Ω] with Ω>0, and a positive bound M on the total admitted weights. Let 3a≤b<4a and g=(4a−b)/a. Denote by e(δ,g) the deterministic minimax error in total blocking weight from the full normalized admittance on that window, with sup error δ. Normalize the error budget to the fixed weight scale (constants can absorb M). Uniformly for small δ>0 and 0<g≤1 there exist strictly positive constants independent of g,δ such that
```
c_0 δ^(C g) ≤ e(δ,g) ≤ C_0 δ^(c g).
```
We do not identify the exact exponent constant. In particular any small fixed target error below the constant in the lower bound requires log(1/δ) of order at least 1/g, and that scale also suffices with a sufficiently large constant. No atomlessness, actual experimental sensitivity, or *relative particle fraction* interpretation is assumed. The lower keeps the transmissive total weight identical across its two alternatives.

## 1. Uniform separated-step polynomial with rate exp(−c g n)

Set the threshold c_*=(b+4a)/2. Translate and scale time affinely to x=(τ−c_*)/L with L=max(c_*−a,4b−c_*), so the full support is in [−1,1] and the gap excludes |x|<g_*=(4a−b)/(2L). In the given range of b, L/a stays between fixed positive bounds, so g_* is comparable to g uniformly.

Map x=cos θ and convolve sign(cos θ) with the nonnegative even Jackson kernel J_m from the [touching-density analysis](../mixed-boundary-ddt-touching-density-cap/README.md). The result is an even trigonometric polynomial, hence a polynomial S_m(x) of degree 2(m−1), with sup ≤1 on [−1,1]. If |x|≥g_* the angular distance to either jump is at least g_* by the Lipschitz bound for cosine. The convolution error there is ≤2∫_|t|≥g_* J_m(t)dt ≤ C/(m³ g_*³), using the normalized kernel tail. Choose m=ceil(C_1/g_*) with a sufficiently large fixed C_1, making the error at most 1/4.

Now apply a degree-r majority amplifier in y=S_m(x): for u=(1+y)/2 take twice the binomial upper half tail minus one. It is bounded by one for y∈[−1,1], and approximates sign(y) exponentially in r when |y|≥3/4, by the fixed-margin elementary binomial estimate. The composition is bounded by one on the entire [-1,1], has degree O(mr), and its error off the central gap is ≤C exp(−c r). Taking r a fixed fraction of n/m, and the trivial polynomial for n smaller than the first-stage degree, gives degree ≤n with error ≤C exp(−c g n), constants uniform in g. Half-shift to approximate the right-band indicator. Its weighted coefficient norm under the fixed affine time map is ≤C_2^n by the cosine expansion and Chebyshev recurrence, uniformly because L/a stays in fixed bounds. The moment estimate of the separated-mass note has uniform α,K for b∈[3a,4a], using a small fixed analytic disk valid for the worst endpoint b=4a. Thus compared model weights differ by
```
C[δ^α C_2^n + exp(−c g n)].
```
Take n a fixed small multiple of log(1/δ). Since g≤1 this is ≤C_0 δ^(c' g), as asserted. This multi-step polynomial avoids an error prefactor diverging as the gap shrinks.

## 2. Matching scale lower from a symmetric separated subinterval

Inside the admitted effective time support take the pair of subintervals corresponding to x∈[-1,-h]∪[h,1] under x=(τ−c_*)/a, where h=(4a−b)/(2a)=g/2∈(0,1/2]. This is permitted: the left segment ends at b and starts at c_*−a≥a, while the right starts at 4a and ends at c_*+a≤4b in the full range b∈[3a,4a]. Write E_n for best polynomial sup approximation error of sign on this pair. Odd symmetrization loses no accuracy, so use P(x)=x R(x²) of degree at most n and let its error be E≤1. On t∈[h²,1],
```
Q(t)=1−t R(t)²,     deg Q≤n,    ||Q||∞≤3E,    Q(0)=1.
```
The classical Chebyshev exterior bound on this interval gives
```
1≤3E |T_n(−(1+h²)/(1−h²))|
  ≤3E [(1+h)/(1−h)]^n.
```
For completeness the exterior bound follows from the n+1 alternating extrema of T_n: if a polynomial exceeded that ratio at an exterior point, subtract a scaled Chebyshev polynomial matching that value. Strictly smaller sup norm forces n alternating interior roots plus that exterior root, impossible for degree n. Therefore E_n≥(1/3) exp(−C h n), using h≤1/2.

By duality of distance to the finite-dimensional subspace of degree-n polynomials in the continuous functions on the pair of intervals, there is a real signed measure of TV at most one annihilating all these polynomials and with integral against sign at least E_n (or take an arbitrarily close value). This is the Hahn–Banach separating functional and Riesz representation on a compact real pair. Its total mass is zero, so the upper interval mass it represents is at least E_n/2. Push it to the physical time support and multiply by a fixed small scale reflecting M. Realize it as an effective difference with
```
Δμ_B=D_(1/4) η_high,      Δμ_T=η_low + D_(1/4) η_high,
```
by assigning positive and negative Jordan parts of these physical differences to the two alternatives. These are admissible nonnegative measures under the total weight cap; their transmissive totals agree because η has zero total mass. This model does not require the perturbations to have densities.

The spectrum difference on every fixed compact frequency band is ≤C q^n, q<1 uniform in g: the disk |τ−c_*|≤2a remains in Re τ>0 and contains the signed support within radius a; on it T(iωτ) is bounded uniformly over the fixed band and all admitted centers. Its degree-n Taylor truncation in τ has geometrically small error on that support, and η annihilates the truncation. Choose n a suitable fixed large multiple of log(1/δ); the same midpoint observations then fit both models, while their blocking totals differ by at least c δ^(C g). This completes the uniform-in-gap scale comparison.

## Replay

Run `python3 check.py | cmp - replay.txt`. It checks rational identities for the exterior-factor map, degree count of the squared approximation, and the symmetric-subinterval embedding for representative g. The continuum approximation and positivity of the physical alternative populations are in the written proof.
