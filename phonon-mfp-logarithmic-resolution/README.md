# Even infinite grating bandwidth gives only logarithmic mean-free-path resolution

Research draft, author checked; no independent review and no experimental dataset.

[Maznev, Johnson and Nelson, Phys. Rev. B 84, 195206](https://doi.org/10.1103/PhysRevB.84.195206) derive the familiar weakly quasiballistic transient-grating suppression factor under a dominant short-mean-free-path heat-capacity approximation. [Sanchez-Martinez et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC6473983/) investigate sensitivity to regularization in mean-free-path reconstruction. Here we give a precise worst-case inverse resolution in an ideal model with this fixed, known scalar kernel. We do not assume it describes arbitrary boundaries, strong quasiballistic transient dynamics or an anisotropic phonon spectrum.

## Kernel and exact uniqueness

Work in fixed units with phonon mean free path Λ∈[0,1]; represent contributions to normalized bulk thermal conductivity by a probability measure μ. Let p=q² be squared grating spatial wavenumber. The ideal attenuation is
```
F_μ(p)=∫ S(sqrt(p) Λ) μ(dΛ),
S(x)=3[1−arctan(x)/x]/x² = 3 ∫₀¹ t²/(1+x² t²) dt.
```
The continuous extension S(0)=1 is used. The integral equality follows by integrating t²/(1+x² t²); it gives an analytic function in p away from the negative cut p≤−1. Expansion at zero identifies the even moments:
```
[p^n] F_μ = (−1)^n [3/(2n+3)] ∫ Λ^(2n) μ(dΛ).
```
Thus exact data on any nonempty positive interval determine μ (analytic uniqueness, polynomial density on Λ², and continuity of the one-to-one square map). If one forms H(q)=∫[1+q²Λ²]⁻¹ μ(dΛ) and G(q)=F_μ(q²), then q³G(q)=3∫₀^q y²H(y)dy and H=G+(q/3)G'. This exact conversion is not a prescription to differentiate noisy data.

## Sharp deterministic noise law in W₁

Observe the full normalized attenuation curve on any fixed interval with an interior in p>0, with deterministic uniform error at most ε. The worst uncertainty in the conductivity-weighted path distribution in Wasserstein distance W₁ on [0,1] is of order
```
1/log(1/ε).
```
The lower bound holds even if the whole nonnegative p axis is supplied at that absolute-error level. Thus extending bandwidth alone cannot remove this logarithmic worst-case obstruction. The theorem concerns bounded-support probability measures, conductivity-weighted paths and a specified kernel, not a bound on branch-resolved lifetimes, temperature calibration, or a realistic count of gratings.

**Upper estimate.** Take two measures consistent with the same data. Their difference transform is analytic and bounded on a fixed bounded complex domain avoiding the negative cut and containing both a positive closed subinterval of measurements and a small circle about zero. Remove the observed subinterval as a slit. The two-constants theorem for the modulus (apply the subharmonic maximum principle to log) gives O(ε^θ) on the fixed circle, with θ>0 the minimum harmonic measure of the slit there. Such a uniform minimum exists by positivity and compactness, choosing the circle disjoint from the slit; denominator bounds follow from the convolution integral on that compact domain. Cauchy's estimate and the coefficient identity then bound the difference of the 2j moments by C(2j+3) r^(-j) ε^θ for fixed small radius r>0.

For any Lipschitz-1 test on [0,1], subtract its value at zero and extend evenly to [−1,1]. Jackson polynomial approximation on an interval gives degree at most 2n and uniform error C/n; averaging with reflection keeps the approximation even, so it is a polynomial in Λ² of degree at most n. Its coefficient absolute sum is bounded by C^n after fixing the interval: a polynomial uniformly bounded on [−1,1] has bounded Chebyshev expansion coefficients, and the recurrence gives an exponential coefficient-sum bound in monomials. Thus the paired integrals differ by O(1/n)+C^n ε^θ. Choose n a sufficiently small constant times log(1/ε), and use Kantorovich duality. In particular the square change of variables does not cause an avoidable square-root loss near Λ=0, because the approximation is made in the original Λ variable.

**Lower estimate, uniform even at arbitrarily large p.** Select a fixed interior interval [a,b]⊂(0,1) of x=Λ². On n+1 equally spaced nodes x_j=a+(b−a)j/n put alternating binomial weights (−1)^j binom(n,j), and normalize the positive and negative parts each by 2^(n−1) into two probability measures. The difference annihilates all polynomial moments of degree<n in x by the finite-difference identity. Its W₁ distance in x is exactly (b−a)/n: the successive cumulative differences are (−1)^j binom(n−1,j)/2^(n−1), whose absolute sum equals one. Passing through Λ=sqrt x keeps separation ≥c/n by bi-Lipschitz comparison on this interval.

For every p≥0 the function S(sqrt(p x)) has a uniform bounded analytic continuation to a fixed complex disk centered at (a+b)/2 containing [a,b] strictly, but staying in Re x>0. Indeed |1+p x t²|≥1 there. Truncate its center Taylor polynomial at degree n−1; the uniform remainder on [a,b] is ≤C ρ^(−n) for a common ρ>1, independent of p. The matched moments cancel the polynomial exactly, so both attenuation curves are indistinguishable by a common absolute perturbation of order ρ^(−n) over the *entire* axis. This gives the lower order. In particular a hypothetical ultrashort grating is not an unrestricted direct probe of the shape of the interior spectrum.

## Accumulation plots

Without a density or feature-width prior one cannot claim a uniform cumulative-distribution error tending to zero: nearby atoms at an interior target threshold have an order-one jump difference but arbitrarily close attenuation data even uniformly over all p. For an upper bound on all-p sensitivity of such atoms one can differentiate the integral in Λ on a compact positive interior interval and use the bounded factor pΛ²t²/(1+pΛ²t²)². Thus W₁ stability does not certify sharper CDF features or arbitrary percentile accuracy. Additional priors or reported coarse-bin intervals are needed.

Run `python3 check.py | cmp - replay.txt` with the standard library. It checks exact moment cancellation and the binomial Wasserstein identity. Model validity, absolute normalization, dimensional support and calibrated thermal response are substantive; this is not a spectrum extracted from an experimental specimen.
