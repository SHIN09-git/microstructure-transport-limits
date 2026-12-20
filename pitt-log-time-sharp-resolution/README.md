# Sharp log-time resolution for known-Biot PITT particle distributions

Analytic note, author self-check, for the open-circuit-adjacent small-step spherical diffusion models in the [Dirichlet mixture note](../pitt-polydisperse-identifiability/README.md) and [the distinct common-D/common-k Robin result](../pitt-robin-common-kinetics-identifiability/README.md). The finite-Robin case **in this note** instead assumes the dimensionless Biot number β is common and known; if radii vary, common β generally does not coincide with common dimensional k and D. The Dirichlet result needs no such finite β assumption. [Li et al.](https://doi.org/10.1016/j.electacta.2012.04.050) give the finite-reactivity spherical forward setting. The noise here is an ideal deterministic L² bound for the **entire log-time normalized current**, not instrument white noise in physical time or a finite acquisition window.

## Spectral weights including the finite reaction

For a sphere of unit radius in time u=t/τ the averaged remaining concentration satisfies
```
Q_β(u)=Σ w_n exp(−α_n² u),    w_n≥0,    Σw_n=1.
```
For β>0, the radial sine transform has v(0)=0, v'(1)+(β−1)v(1)=0, and α_n cot α_n=1−β. Orthogonally expanding the initial v(r)=r gives
```
w_n = 3( ∫_0^1 r sin(α_n r) dr )² / ∫_0^1 sin²(α_n r) dr
    = 6 β²/[α_n²(α_n²+β²−β)].
```
At Dirichlet, α_n=nπ and w_n=6/(π² n²). In all cases w_1≥6/π²>1/2. Indeed the first root α lies in (0,π) for any positive finite β. Write g(r)=sin(αr)/r and μ(dr)=r²dr. Then w_1=3(∫g dμ)²/∫g²dμ. The α logarithmic derivative is 2[E_(gμ) h−E_(g²μ) h] with h(r)=r cot(αr), expectations under normalized densities. Both h and g are decreasing in r for α∈(0,π); hence the covariance of h and g with respect to gμ is nonnegative, and the derivative is nonpositive. The endpoint at α=π gives the claimed bound. Thus the first modal weight dominates the sum of all remaining weights even at the fastest possible boundary.

## Full log-time observation and sharp deterministic rate

Let x=log t, y=log τ and let f(y) be the active-volume distribution density. The normalized current multiplied by t is the convolution K_β*f, where
```
K_β(x) = Σ w_n α_n² exp(x) exp[−α_n² exp(x)] .
```
This kernel has integral 1. Change variables in each term, so with e^(−i ξ x) convention:
```
Khat_β(ξ) = Γ(1−iξ) Σ_n w_n (α_n²)^(iξ).
```
The phasor sum has modulus between 2w_1−1≥12/π²−1 and 1 by the previous modal bound. The standard gamma reflection identity gives |Γ(1−iξ)|²=π|ξ|/sinh(π|ξ|), with value 1 at zero. In particular exact data identify the log-time distribution, also for a finite measure, and the magnitude decay is uniformly exponential with polynomial prefactor, independent of finite or infinite known β. The result does not require recovering complex zeros.

For any positive integer j, take f in a fixed H^j ball of probability densities supported on a fixed log-time interval with nonempty interior. If ||noisy_full_log_current−true||₂≤ε, spectral cutoff at N=(1/π) log(1/ε) gives
```
worst-case ||fhat−f||₂ ≤ C [log(1/ε)]^(−j).
```
Indeed the tail is ≤C N^(−j) in input L², while the retained multiplier inverse norm is at most C exp(πN/2). One may project to the admissible class in L² without changing the order. Constants are uniform in known β, which affects noise-free translation/rescaling of the kernel but not its absolute Fourier inverse envelope.

A matching lower bound holds on any such class with slack containing a smooth positive baseline on an interior subinterval. Here is a compact-support construction with true probability densities. Place a smooth fixed cutoff χ, identically 1 near the center of that subinterval, and take
```
g_N(x)=N^(1/4) χ(x) exp(−N x²) cos(Nx).
```
Center x locally at zero. Its L² norm is bounded above and below, H^j norm is O(N^j) by direct derivatives, and sup norm is O(N^(1/4)). Its mean is exponentially small: the untruncated Gaussian integral is N^(−1/4) times an exp(−N/4) factor, and the cutoff error outside the center is exponentially small. Subtract this mean times a fixed compactly supported smooth unit-integral bump in the same subinterval. In Fourier L² the corrected g_N is exponentially small on |ξ|≤N/2: the full Gaussian is centered at ±N with width O(sqrt N), and both the cutoff error by Plancherel and the mean correction are exponentially small. On |ξ|>N/2 the forward kernel multiplier is exponentially small uniformly in β. Therefore f0 ± a N^(−j) g_N (with corrected g_N and fixed small a) are positive normalized admissible profiles, separated by order N^(−j) in physical input L² and exponentially close in observation. Positivity follows from the baseline lower bound where perturbations live and N^(1/4−j)→0. Choose N proportional to log(1/ε) and use indistinguishability under midpoint deterministic noise. This lower bound already applies to the full log-current observation; shortening the window cannot evade it, though the matching upper bound is not asserted for a finite window.

## Why the known-Biot assumption really matters

For two different finite Biot numbers β1,β2 take any scale T>0. Under β1 let τ take T/α_(β2,n)² with weights w_(β2,n); under β2 let τ take T/α_(β1,n)² with weights w_(β1,n). The observed deficits are exactly the same, with mixed rates α_(β1,m)² α_(β2,n)²/T and the product weights. Both time laws are bounded above, but their supports accumulate at zero; this example does not classify unknown β with a positive minimum radius. They have finite accessible area moment when each uses a common within-population diffusivity: for finite β, w_n=O(n^(−4)), so Σ w_n α_n<∞. Even if total accessible area per volume is supplied, the two models can both match it by choosing their separate common D according to the area moment calibration. Those D values differ: as β increases, the spectral moment Σ w_n α_n strictly increases, since it is a positive constant times ∫_0^∞ [1−Q_β(u)]u^(−3/2)du and Q_β strictly decreases for u>0 by the parabolic maximum principle for positive Robin decay. Finite moment follows by the same weight estimate. This is not a counterexample to the common dimensional reaction velocity result: realizing constant β while R varies generally requires particle-dependent k=βD/R, whereas that result holds k fixed across particles. No microscopic material laws or data are inferred from this exact alias.

## Replay

Run `python3 check.py | cmp - replay.txt` for independent Robin root brackets, the modal dominance, and reversible finite product-weight summation in the unknown-Biot alias. A finite truncated sum is only a checker of the product identity, not a finite-particle exact alias for the complete spectra.
