# Testing whether a scalar phase-field law admits a variational representation

Author-checked research draft; no independent review or experiment.

The [quadratic two-tone result](https://github.com/SHIN09-git/microstructure-transport-limits/tree/0661b436cef21f82a2b073c134d4e54c621fc970/spinodal-two-tone-identification) identifies mobility and square-gradient shape **if** the standard variational chemical-potential relation is assumed. Here a third-order readout gives an independent, derivative-free-in-composition test of whether the *observed operator* even admits that representation. It does not identify a microscopic chemical potential if nonvariational alternatives generate the same concentration data. [Brunk–Egger–Habrich](https://doi.org/10.1088/1361-6420/acca44) study a narrower constant-gradient-coefficient inverse, and [Zhao et al.](https://web.mit.edu/braatzgroup/Zhao_PhysRevLett_2020.pdf) use image-based regression rather than this controlled local harmonic design.

## Exact observable flux coefficients

On the same periodic scalar model allow
```
μ=f'(c)−κ(c)c_xx−λ(c)c_x²,     c_t=∂_x[M(c) μ_x].
```
This is variational from ∫(f+κc_x²/2) precisely when λ=κ'/2 in this specified representation. Expanding the flux gives four coefficients:
```
M μ_x = B c_x − A c_xxx − D c_x c_xx − H c_x³,
A=Mκ,   B=Mf'',   D=M(κ'+2λ),   H=Mλ'.
```
The linear dispersion gives A,B. Exact second-order two-tone data give D/2 in place of G in the preceding paper, along with A',B'. Thus quadratic data alone cannot tell λ from κ': always interpreting the extracted D/2 as Mκ' is an assumption, not an inference.

For c=m+ε u and u=cos x+cos4x, the coefficient of ε³ in c_t is
```
(B''/2)∂_x(u²u_x) − (A''/2)∂_x(u²u_xxx)
−D'∂_x(u u_x u_xx) − H∂_x(u_x³).
```
The four independent cosine channels at frequencies 3,12,6,9 give, acting on (B'',A'',D',H), the exact matrix
```
[  -3/8     -3/8     -3/4     -3/4 ]
[  -6      -96      -192     -192  ]
[  -9/2    -99/2    -63/2     -18  ]
[ -81/8  -1161/8    -189     -108  ]
```
with determinant 4428675/32. Thus H is obtained pointwise in concentration without differentiating noisy lower-order fitted curves. The ideal odd-amplitude difference at these frequencies has no linear signal and, after division by ε³, bias O(ε²) under a fifth-order amplitude Taylor bound. Uniform initial time-derivative read errors δ give O(ε²+δ/ε³), hence the upper error construction O(δ^(2/5)), no general minimax claim. The same amplitude leaves smaller or comparable errors in the lower channels. These are time-derivative readouts, not finite-time growth factors.

## Exact and robust consistency criterion

Assume A>0 and let P=D/(2A). If the observed operator has a variational representative, then P=(ln κ)' and
```
P' = 2H/A − P² .
```
Conversely, if this identity holds on the concentration interval, reconstruct κ>0 by integrating P, let M=A/κ, f''=B/M and choose λ=κ'/2. Then all four flux coefficients coincide exactly. Thus the identity is necessary and sufficient for existence of a variational representative under this flux ansatz. Its integral form is a practical shape check:
```
P(c₂)−P(c₁) = ∫_(c₁)^(c₂) [2H/A−P²] dc .
```
It compares finite composition intervals, and does not estimate a derivative of measured P. Normalization of κ at one point fixes the constant scale; affine additions to f remain unobservable.

There is also an approximate converse in a fixed compact concentration interval: if the integral discrepancy from a fixed reference c₀ is at most ε uniformly in c, with P,H/A bounded and A bounded above and away from zero, then the coefficient tuple is within O(ε) of a variational one, leaving A,B,H unchanged. Solve p'=2H/A−p², p(c₀)=P(c₀). As long as p stays within one of the fixed bound for P, the difference between their integral equations is bounded by ε+C∫|p−P|. Gronwall and continuation to both ends give ||p−P||∞≤Cε for small enough ε. Replace D by 2A p; the resulting tuple meets the identity and the coefficient change is O(ε). This test is for a model family, not a test of the underlying microscopic irreversibility. Noise and reproducibility of coefficient functions must still be quantified.

## Dynamic equivalence cannot prove that the true chemical potential is variational

All representations of the same generalized coefficient tuple can be described by the ratio z=λ/κ. Putting q=(ln κ)' gives q=2(P−z) and
```
z' = H/A − 2P z + 2 z² .
```
Choose any initial z value whose solution continues on the interval, and any positive initial scale κ. Integrate q to get positive κ, then set M=A/κ, f''=B/M and λ=zκ. These reproduce the whole nonlinear operator, not just the first three harmonics, so equivalent laws cannot be separated by watching additional concentration trajectories. If the variational representative exists, it is the special choice z=P/2 up to energy scale. Even then there can be many nonvariational representatives.

Explicit example on a short composition interval around 0: take A=1, D=H=0, B constant. Besides κ=1, M=1, λ=0, set κ=1−2a c>0, M=1/κ, λ=a and f''=Bκ. For a≠0 one has λ=−κ'/2 rather than κ'/2, yet the full operator is exactly c_t=B c_xx−c_xxxx. Independent information on κ's shape or the chemical potential would distinguish these interpretations; concentration readouts alone cannot. This example is a constitutive gauge, not a modification of a real specimen.

Run `python3 check.py | cmp - replay.txt` using SymPy. It checks the exact cubic harmonic coefficients and the alternative-law cancellation. The generalized scalar fourth-order flux is an explicit model restriction, not a statement about multiphase kinetics, unknown nonlinear optics, or an actual instrument.
