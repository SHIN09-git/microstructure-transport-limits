# Harmonic bandwidth versus recoverable thermal-shear depth

Research draft, author checked, no experiment or independent review.

The [volumetric-heating shear model](https://github.com/SHIN09-git/microstructure-transport-limits/tree/45dad8bca194a6d1b6d249d31724399b9ae53416/volumetric-thermal-shear-inverse) gave exact identifiability and a sharp finite real-Laplace-window error law. The same idealization admits an explicit bandwidth–noise law for actual **complex harmonic transfer**. This does not convert phase-only thermoreflectance to complex data. The comparison is to an observation of the calibrated complex spatial Fourier coefficient (signed spatial and temporal phases) of a known volume source through the same front face.

## Result

Keep every geometric, deposition, registered observation and Lipschitz-prior assumption of the linked model. For each of the two noncollinear spatial modes k observe the complex coefficient
```
Z_k(iω) = F_k(Γ_k(iω)) / [a Γ_k(iω)],
Γ_k(w) = sqrt[(kᵀ S k + w)/a],
F_k(γ) = ∫₀ᴸ e^(−γz) A(z)e^(ik·B(z)) dz.
```
Here w is the temporal rate multiplied by known C, so ω denotes that rescaled frequency. The square root is positive on real w>0. Read the entire symmetric band |ω|≤Ω (it is enough to know both ±k complex spatial coefficients at positive temporal frequencies because the fields' true time-domain temperatures are real). Noise is uniform absolute error ε in unscaled Z. For any Ω≥a fixed Ω₀>0, including Ω=∞, the deterministic worst-case L² uncertainty in integrated shear B is, up to constants uniform in Ω,
```
[1 + log_+(log(1/ε)/(1+sqrt(Ω)))] / log(1/ε).
```
Dimensional bandwidth is first expressed in the fixed model units: replacing 1+sqrt(Ω) by any fixed positive constant times it changes the order only. Minimum and maximum are for an entire observation class, not a sample and not a claim about a specific experimental noise. In particular, fixed bandwidth gives the iterated-log penalty, while sufficiently increasing bandwidth eventually saturates at inverse log. No finite-read upper bound for harmonic data is asserted.

## Upper estimate: analytic continuation without a collapsing exponent

Two models consistent with the readings have differences δZ of size at most 2ε on the measured axis. Set Ω'=min(Ω,n²) for an integer n eventually large and consider f(w)=δF_k(Γ_k(w)). In the right half-plane this is analytic and bounded by a fixed 2∫ A, since Re Γ_k >0. On the imaginary diameter of the right half disk of radius Ω', |f|≤Cε(1+sqrt(Ω'))≤Cε(1+n). The circular arc only uses the global constant bound. At real 0<t≤Ω'/2 the harmonic measure of the diameter is
```
1−(4/π) arctan(t/Ω') ≥ 1−(4/π) arctan(1/2) > 2/5.
```
For a derivation, solve the unit half-disk Dirichlet problem with value 1 on the semicircle and 0 on the diameter: on the positive axis the odd cosine series is (4/π)Σ_(j≥0)(−1)^j t^(2j+1)/(2j+1). The two-constants estimate (apply maximum principle to the subharmonic log modulus, regularizing the zeros or using its standard harmonic majorant) then gives |f(t)|≤C[ε(1+n)]^(2/5) on this real segment. Boundary junctions have harmonic measure zero. In particular the continuation exponent stays fixed as Ω' grows.

Choose fixed w₀∈(0,Ω₀/4); for real w from w₀ to Ω'/2 the real γ interval starts at fixed Γ_k(w₀), and its span is comparable to max(1,sqrt(Ω')), with constants allowed to depend on Ω₀ and the fixed reduced coefficients. Use n+1 equally spaced nodes beginning there with step h=min(1,span/n). The linked real-window proof used the substitution y=(1−e^(−hz))/(1−e^(−hL)); it applies unchanged because h≤1 and the initial attenuation weight is fixed. Its recovered degree-n projection is bounded by
```
C [ε(1+n)]^(2/5) exp{ C₁ n [1+log_+(n/(1+sqrt(Ω)))] },
```
while the tail has L² norm O(1/n). The key coefficient bound follows directly from binomial finite differences applied at these equally spaced nodes, amplification (2/(1−e^(−hL)))^n times an exponential Legendre coefficient bound. Choose n to be a small constant times the reciprocal of the asserted rate; then the projection noise is o(1/n). The two phases lift jointly with B(0)=0 as in the linked proof, giving the upper bound. This proof only uses a bounded subband even when Ω=∞, and does not multiply noisy temperature by an unbounded factor.

## Lower estimate: all frequencies, with the exact nonlinear cancellation

Use the two opposite arcsine profiles from the linked paper, with polynomial moment cancellation on a strictly interior interval [ℓ,ℓ+d] where d<ℓ/(2sqrt(2)). Their B separation is ≥c/N; only one mode differs. For the exact weighted phase difference all moments up to order N−5 vanish, including centered moments at ℓ. With n=N−4, the integral remainder of e^(−Γz) at ℓ is bounded by e^(−ℓ Re Γ)|Γ d|^n/n!, since Re Γ≥0. Along the harmonic axis Re Γ≥|Γ|/sqrt(2); also |Γ|≤C(1+sqrt(Ω)) on a finite band and |Γ| is bounded away from zero globally for nonzero k. The unscaled Z separation is thus uniformly bounded by
```
(C/N) min{ [C'(1+sqrt(Ω))/n]^n, (sqrt(2)d/ℓ)^n },
```
where the second expression uses sup_(x≥0) e^(−ℓ x)(sqrt(2)d x)^n/n! ≤(sqrt(2)d/ℓ)^n and applies even with Ω=∞. This is bounded by (C/N)exp{−c n [1+log_+(n/(1+sqrt(Ω)))]}. Choose N a sufficiently large constant times the reciprocal of the asserted rate; the uniform difference falls below 2ε. The midpoint of the two signed complex data functions is an admissible common record, yielding a minimax lower bound. Exact layer shear b=aB' still has no uniformly vanishing L² error without an extra smoothness prior, even with unbounded bandwidth.

For clarity, the elementary inversion of n[1+log_+(n/D)] at H=log(1/ε) gives order H/[1+log_+(H/D)]; if u=log_+(H/D), then 1+max(0,u−log(1+u)) lies between (1+u)/2 and 1+u. Thus the order comparisons are uniform over bandwidth and need no interchange of small-error and infinite-band limits.

## Verify

Run `python3 check.py | cmp - replay.txt`. It checks the stability exponent and bandwidth scaling arithmetic, not the analytical continuation proof. All constitutive assumptions are those of an ideal anisotropic Fourier medium, with source profile and reduced coefficients known. No claim about a standard transducer suppressing shear blindness, significance ranking, or applicability to an actual device.
