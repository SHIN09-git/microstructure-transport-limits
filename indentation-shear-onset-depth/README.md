# A high-wavenumber compliance defect locates the first shear-grading depth

Research draft, author self-checked; no independent review, experiment, or claim of reliable depth determination from finite noisy data. Uses the [static sagittal/anti-plane defect](../indentation-shear-grade-defect/README.md), not a dynamic Love-wave spectrum. Related half-line inverse literature such as [Gesztesy and Simon's local Borg–Marchenko results](https://arxiv.org/abs/math/9910089) locates a discrepancy depth from the decay of a Weyl-function difference to a specified reference. The observable here is different: four calibrated static compliance channels of the **same** material, no provided homogeneous shear impedance or independently measured compressibility curve.

**Theorem.** Under the bounded-moduli and bounded B′ assumptions of the previous note, let B=1/(2μ) and a=inf supp B′, with a<∞ and B′ not identically zero. From the static defect D=C_N+C_T−2C_X−C_SH one obtains
     
     lim_(k→∞) [−log D(k)/(2k)] = a.
     
In particular a homogeneous surface collar ends at depth a, independently of how the first Lamé coefficient changes. This also has a polynomial scale: if B′ has a fixed leading power B′(a+t)=c t^p+o(t^p) as t↓0 with c≠0 and p≥0, then 
     
     D(k) is of order exp(−2ka) k^(−2p−3).
     
This is a two-sided order, not a limiting coefficient. If B′ is flat at its onset the exponential depth statement still holds, without this polynomial conclusion. If μ is constant, D=0 as in the earlier theorem and a is infinite by convention. Uniform high-frequency asymptotics are not statements about accessible experimental wavenumbers.

## Wavelength-independent energy comparison at high k

The previous note compares D to the squared dual norm of k B′ ρ_free=e^(−kz)B′ acting on H^1_(0,k), with norm ||ψ||_(1,k)²=∫(|ψ′|²+k²|ψ|²) and ψ(0)=0. For all k≥max(1,2||(B′)_+||∞/a_min) the comparison constants can be chosen independent of k. Indeed the sagittal residual coefficient is then bounded below by a_min/2; B bounds give fixed equivalence of energy norms. The remaining step uses v=ρ−ρ_free with zero trace, for which ||v′+kv||²=||v′||²+k²||v||² by integration by parts. Thus the control of v in the previous proof costs no k-dependent constant. The upper bound chooses the same free Airy stress and uses exactly the anti-plane energy gap. This gives the uniform comparison even if B′ changes sign. Fixed-temperature mechanical quasistatic coefficients are assumed.

## Depth and boundary order

Since B′ is bounded and vanishes before a,
     
     ||e^(−kz)B′||_(1,k)^* ≤ ||e^(−kz) B′||₂/k ≤ C e^(−ka) k^(−3/2).
     
For the opposite exponential bound, in every interval (a,a+η) there is a smaller subinterval where B′ has fixed nonzero sign and is bounded away from zero (same conclusion if onset is 0, choose a strictly interior subinterval). Test with a fixed smooth nonnegative bump there. Its norm is O(1+k), and the weighted pairing is at least c_η e^(−k(a+η)). Taking squared norms and then η→0 yields the depth limit without global sign assumptions.

If B′(a+t)=c t^p+o(t^p), the upper L² bound improves to C e^(−ka) k^(−p−1/2) by change of variables near a and exponentially negligible contribution farther away. For the matching lower, choose a fixed nonnegative bump ψ(t) supported in 1<t<2 and test with ψ(k(z−a)). It has norm comparable to k^(1/2), while the numerator is asymptotic to c e^(−ka) k^(−p−1)∫ψ(t)t^p e^(−t)dt. This yields the previous polynomial order after squaring. The argument still works for a=0 because the chosen test vanishes at the surface.

## No uniform noisy onset stability without a minimum change

A tiny smooth grading bump placed much shallower than an existing nonzero buried shear contrast changes the defined onset by a macroscopic depth, while its effect on all elastic compliances for k≥k_min>0 is arbitrarily small. Indeed the homogeneous-half-space mode energies of two uniformly bounded coercive stiffness profiles are comparable for each k. A pointwise stiffness perturbation of size d changes positive compliance quadratic forms by relative O(d) by the variational resolvent (or two monotonic multiplicative bounds); the norm scale is O(1/k) for k≥k_min by comparison with constant energy forms. Thus the whole data discrepancy can be made O(d/k_min) while the onset jumps. The noiseless limit above is not a uniform finite-band depth estimator unless the contrast geometry and amplitude are independently constrained.

Run python3 check.py | cmp - replay.txt for exact high-k threshold and scaling exponents. The asymptotic proof does not rely on simulated high-frequency values.