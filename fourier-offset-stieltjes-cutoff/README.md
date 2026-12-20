# Pure Fourier heat can fail passive-relaxation tests with an offset probe

Research note, author checked, not peer reviewed. [Feser and Cahill](https://doi.org/10.1063/1.4757863) derive offset-beam thermoreflectance responses to measure in-plane heat transport. Our [collocated thermal-wave diagnostics](../cattaneo-two-frequency-certificate/README.md) intentionally require an input/output geometry in which all passive Fourier spectral weights are nonnegative. Here an exactly **homogeneous Fourier** half-space with displaced Gaussian heat and probe spots violates that comparison beyond a certified offset threshold. The underlying thermal operator is still passive and diffusive; it is the spatially noncollocated transfer that need not be Stieltjes. No conclusion is drawn about a particular instrument's offset, transducer, or non-Fourier content.

Let D be diffusivity, and suppose the product of the two centered beam Fourier envelopes is proportional to exp(−B|ξ|²), B>0. Let d be their lateral offset distance, and put ρ=d²/(4B). Apart from positive normalization, the Fourier surface impulse between the two ports, in time u=D t/B, is
```
h_ρ(u)= u^(-1/2) (1+u)^(-1) exp[−ρ/(1+u)].
```
There is a unique cutoff parameter ρ_* such that the normalized transfer has a nonnegative relaxation spectrum exactly for 0≤ρ≤ρ_*, and we certify
```
2.2793 ≤ ρ_* < 2.2794 .
```
This narrow numerical bracket is established with rational enclosures on the ideal model, not statistical confidence or measured geometry. In particular unequal centered Gaussian widths themselves do not invalidate this particular positivity premise; their displacement can.

## 1. Exact spectral criterion for an offset Fourier port

The formula for h follows directly by the lateral Fourier heat kernel: the homogeneous half-space contributes t^(-1/2) exp(−D t |ξ|²) at the surface, and Gaussian weighting times a lateral translation adds exp(−B |ξ|²) exp(i ξ·d). Integrating the Gaussian in two lateral dimensions gives the stated (B+Dt)^(-1) exp[−d²/(4(B+Dt))] factor.

Set K_ρ(r)=exp(−r) J_0(2 sqrt(ρr)). Its Laplace transform in u is (1+u)^(-1) exp[−ρ/(1+u)], verified by integrating the Bessel power series (absolutely summable after the exponential weight). Multiplying by the transform of x^(-1/2)/sqrt(π) gives the signed relaxation density
```
f_ρ(x)/sqrt(π),   f_ρ(x)=∫_0^x e^(−r) J_0(2 sqrt(ρr)) (x−r)^(-1/2) dr .
```
It is continuous at x>0 with at most the elementary integrable growth needed for the Laplace transform. Uniqueness of the Laplace transform on measures after exponential weighting implies that the response admits a positive relaxation spectrum exactly when f_ρ(x)≥0 for all x>0. A real additive contact would just add an instantaneous feedthrough and would not alter this condition.

If positivity holds at ρ_2, it also holds at every smaller ρ_1: multiply h_(ρ_2) by exp[(ρ_2−ρ_1)/(1+u)], which is the sum of nonnegative multiples of the completely monotone powers (1+u)^(-j) (including the constant). Products correspond to positive convolution of the decay-rate measures. Thus the admissible offsets form an initial interval, closed by continuity of f in ρ at each fixed x. Certifying positivity and negativity at the two stated values brackets its endpoint.

## 2. Rational enclosure for the bracket

Normalize the spectral density by g_ρ(x)=f_ρ(x)/(2 sqrt(x)) for x>0 and extend it at zero as 1. The substitution r=x(1−u²) yields the entire real series
```
g_ρ(x)=∫_0^1 K_ρ(x(1−u²))du = Σ_(j≥0) (−1)^j c_j I_j x^j,
c_j=Σ_(l=0)^j ρ^l /[(l!)²(j−l)!],
I_0=1,   I_(j+1)= I_j (2j+2)/(2j+3).
```
For efficiency the checker generates c by c_0=1, c_1=1+ρ and (j+1)² c_(j+1)=(2j+1+ρ)c_j−c_(j−1), from the differential equation of exp(z) Σ ρ^l z^l/(l!)². The coefficient bound (j+1)c_(j+1)≤(1+ρ)c_j follows directly by splitting the factor j+1=(j+1−l)+l in the positive coefficient sum. Thus on [0,32] the alternating terms decrease past the chosen degree 180. Their first omitted magnitude at x=32 is checked exactly below 2^-130 at both parameters.

The proof on [0,32] is a verified interval cover, not just testing grid points. The angular integral of J_0 gives |J_0|≤1 and |(d/dr)J_0(2 sqrt(ρr))|≤ρ, using |sin z|≤|z| and mean cos²=1/2. Hence |g_ρ'|≤(2/3)(1+ρ). Evaluate the degree-180 series at each dyadic subinterval midpoint with fixed-point integer floor arithmetic for a rigorous lower bound, subtract the tail, and compare with the Lipschitz radius of that subinterval. At ρ=22793/10000 the adaptive dyadic cover passes in 37,931 subintervals (maximum depth 24). For ρ=11397/5000, upward rounding at the exact witness x=21029/10000 certifies g_ρ(x)<−10^-8.

It remains to check positivity beyond the covered range for the lower parameter. The total integral of K_ρ is e^(−ρ). For x≥32,
```
|sqrt(x) f_ρ(x)−e^(−ρ)| ≤ 2/x+2x exp(−x/2)+exp(−x).
```
Split the integral at x/2, use |J_0|≤1 and (1−r/x)^(-1/2)−1≤2r/x on the first half, then use the exponential bound on the second half and the missing tail beyond x. At x≥32 the right side is less than 1/13, while e^(−ρ)>e^(−5/2)>1/13 for the lower parameter; the rational certificate verifies coarse exponential inequalities sufficient for this comparison. Thus the lower positivity certificate covers the entire half-line. Because f is continuous and a strictly negative witness exists at the upper value, that upper inequality is strict.

The cutoff concerns the **entire positive relaxation representation**. A spectrum below the cutoff is not a proof that a model was Fourier, and above it a failure of a collocated diagnostic is not evidence of heat waves if the measurement was actually offset. A centered setup, or a calibrated transfer model including the known offset, is needed before applying a positive-spectrum rejection.

## Replay

Run `python3 check.py | cmp - replay.txt`. The certificate uses exact fractional recurrence coefficients, integer directed bounds in polynomial evaluation, adaptive dyadic Lipschitz covering and rational tails; there is no floating-point sign test. It takes several seconds depending on the Python runtime.
