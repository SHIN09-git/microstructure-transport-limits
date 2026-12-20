# A sharp noise law for the phonon accumulation curve under a density prior

Research draft, author checked; no independent review or real spectrum fit.

The [mean-free-path inverse bound](https://github.com/SHIN09-git/microstructure-transport-limits/tree/1c425d64df68cd83acc94087ffc386bab1c76fe4/phonon-mfp-logarithmic-resolution) gives logarithmic W₁ resolution for the [Maznev–Johnson–Nelson suppression kernel](https://doi.org/10.1103/PhysRevB.84.195206), but arbitrary atoms prevent any uniform accumulation-curve accuracy. [Regularization tests for MFP reconstruction](https://pmc.ncbi.nlm.nih.gov/articles/PMC6473983/) highlight why the chosen prior matters. We quantify that dependence: assume a uniformly bounded density, optionally Hölder smooth, and obtain a sharp uniform accumulation-curve noise law. Smoothness is a substantive spectral prior, not proved by fitting the data.

## Statement

On fixed Λ∈[0,1], let μ have probability density ρ, uniformly bounded, with uniform C^{0,α} seminorm if 0<α≤1; α=0 denotes bounded density only. Assume a nontrivial prior margin around the uniform density. Measure
```
F(p)=∫ S(sqrt(p)Λ) μ(dΛ)
```
with deterministic uniform error ε on a fixed positive band containing an interval, in the calibrated kernel model. For the CDF C(ℓ)=μ([0,ℓ]) the sharp uniform uncertainty order is
```
[log(1/ε)]^(−(1+α)).
```
The rate is also sharp at any fixed interior threshold and for W₁ on this class. Even all nonnegative p cannot improve the worst-case exponent. Without a density bound, the uniform CDF non-identifiability in noise from the preceding paper returns. We do not address a known finite atom dictionary, unknown support, optical offset or a heterogeneous transient kernel.

## Upper: integrate the angle-transformed density before polynomial smoothing

As in the preceding paper, two measures consistent with the same band have even moment errors ≤C(2j+3) r^(−j) ε^θ for fixed r,θ>0, via bounded holomorphic continuation and Cauchy. Extend their signed density difference evenly to [−1,1] with a factor 1/2, so it has zero total mass. Substitute Λ=cos t and let g(t)= (1/2)(ρ₁−ρ₂)(|cos t|) |sin t|, extended to an even 2π-periodic function. It is bounded and uniformly C^{0,α} for α>0. Its cosine Fourier coefficients are Chebyshev moment differences: on [0,π], the signed pushforward is g(t)dt. Odd modes vanish by symmetry and the even Chebyshev polynomials are degree j in Λ², with exponentially bounded coefficient sum. Hence all g coefficients through order n are controlled by C^n ε^θ.

Let U(t)=∫₀ᵗ g(s) ds. Since the period integral vanishes and g is even, U is periodic odd. Nonzero Fourier coefficients are those of g divided by the frequency with the usual imaginary factor; the constant coefficient vanishes. The CDF difference at ℓ is a fixed multiple (up to sign) of U evaluated at arccos ℓ, because the integral from Λ=0 to ℓ is the angle integral from arccos ℓ to π/2 and U(π/2)=0 for the zero-total even signed density. Uniform CDF bounds therefore follow from ||U||∞.

Convolve U with the usual even Jackson kernel formed by normalizing [sin(m t/2)/sin(t/2)]⁴. It has trigonometric degree O(m), is nonnegative, and has absolute (1+α)-moment O(m^(−1−α)): on |t|≤1/m its bound is O(m), off that interval O(m⁻³ |t|⁻⁴). At α=0, U is Lipschitz so the moment-1 bound suffices. At α>0, subtract the first derivative term in Taylor's formula for U and use its C^{0,α} derivative; the linear contribution cancels against the even kernel. Thus the smoothed U approximates U uniformly to order m^(−1−α); its sup norm is bounded by a polynomial in m times C^m ε^θ by the finite measured moments. Choose m a small constant times log(1/ε). W₁ follows as the integral of |CDF difference| on the bounded support.

## Lower: oscillatory smooth-enough densities with exact matched moments

To place the lower bound at any selected interior Λ*, choose a fixed interval [a,b]⊂(0,1) in x=Λ² centered at (Λ*)², and map it affinely to u∈[−1,1]. Perturb the uniform density with opposite signs of the function obtained by pushing back to Λ the following signed density on the x interval:
```
d n^(−α) (1−u²)^(3/2) T_n(u),
```
where d>0 is fixed sufficiently small and T_n(cos t)=cos(nt). The Jacobian 2Λ is smooth on the interval, and the perturbation is zero outside, with matching zero endpoint derivatives. Its unscaled sup bound is O(1) and derivative O(n), so after n⁻α scaling the C^{0,α} bound is uniform by interpolation. Normalization follows from the zero constant moment. The perturbations preserve the assumed positive margins.

Under u=cos t, pairing the signed perturbation with any degree-j polynomial gives the integral of cos(nt) times a polynomial in cos t of degree ≤j+4. Thus all moments through j<n−4 vanish exactly. Uniformly over the *whole* p axis the kernel is analytic in a fixed disk around the chosen x interval in Re x>0 (previous note), yielding an attenuation discrepancy O(ρ_*^(−n)) with ρ_*>1 fixed. At the desired threshold u=0, the accumulation difference has size at least c n^(−1−α) for odd n: integration of sin⁴(t)cos(nt) from π/2 to π gives −sin(nπ/2)/n plus O(n⁻²) by integration by parts twice. The same asymptotics on an interior angular subinterval show its absolute integral over thresholds is also ≳n^(−1−α): sin⁴ stays positive there and the oscillation's mean absolute sine is bounded below. The two candidate laws can share any noise record centered between them at the exponentially small attenuation scale. Odd n spacing is bounded, so the lower orders hold for all sufficiently small ε, not just an isolated subsequence.

Run `python3 check.py | cmp - replay.txt` using exact rational coefficient arithmetic. These are density-prior-dependent information bounds for an ideal normalized grating response, not instrument resolution or a fitted spectrum.
