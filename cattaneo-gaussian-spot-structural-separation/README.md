# A collocated Gaussian spot hides, but cannot exactly erase, the Cattaneo-wave signature

Research note, author checked, not peer reviewed. The [single lateral-mode threshold](../cattaneo-collocated-stieltjes-threshold/README.md) and finite Fourier-mode diagnostics do not by themselves apply to a finite Gaussian laser spot, which averages lateral modes. We solve a particular **collocated Gaussian flux/temperature port on a homogeneous Maxwell–Cattaneo half-space**. Same spatial Fourier projection is used for input and measurement (positive Gaussian spectral weight); no optical transducer, uncertain absorptance, noncollocated phase readout, anisotropy, or experimental correction enters this model. This is not a fit to [Zenji et al.'s ultrabroad-band experiment](https://doi.org/10.1038/s43246-024-00572-7).

In the dimensionless variables p,a of the threshold note, circular Gaussian averaging in two lateral dimensions gives weight (b e^{-b a}da), (b>0), after normalization. Thus large b means a broad real-space spot that suppresses high lateral wave numbers. Define
```
Z_b^G(p) = ∫_0^∞ b e^(−b a) (1+p)/sqrt(p²+p+a) da.
```
There is **no** positive Stieltjes relaxation spectrum, even with a real contact offset, that exactly equals this transfer for any finite b. Nonetheless for any fixed compact nontrivial observation band on the positive imaginary axis, its distance to that class is exponentially small in broad-spot parameter b, up to constants in the exponent:
```
c exp(−C b) ≤ inf_passive F sup_band |Z_b^G−F| ≤ C_1 exp(−b/4),   b sufficiently large.
```
We do not identify the optimal exponential constant. The upper already shows why a finite Gaussian spot can conceal a truly non-Fourier mechanism at fixed noise, even though it does not create an exact structural equivalence. The comparison class is all collocated self-adjoint passive positive relaxations, not just homogeneous Fourier half-spaces.

## 1. Closed Gaussian integral and exact analytic obstruction

Let (q=p(p+1)) and (r(p)=sqrt p,sqrt{p+1}) with principal factors. For real p>0 direct substitution in the Gaussian integral gives
```
Z_b^G(p) = sqrt(π b) (1+p) exp(b q) erfc(sqrt(b) r(p)).
```
Indeed after shifting the integration variable by q, the integral is the incomplete Gaussian gamma integral with starting value b q. The closed expression gives the analytic continuation to the cut plane excluding the nonpositive real axis. Although averaging has removed the *individual off-axis branch singularities* of the mode formula from its resulting closed continuation, a different obstruction remains.

Continue p on the ray p=−R+iR/4 with R→∞. Here (operatorname{Re}q	o+infty), (r(p)sim p) and (operatorname{Re}[-r(p)]>0). For (operatorname{Re}w>0),
```
erfc(w)=(2/sqrt π) exp(−w²) ∫_0^∞ exp(−t²−2wt)dt,
|erfc(w)| ≤ exp(−Re(w²))/(sqrt π Re w).
```
The identity follows by shifting the endpoint of the Gaussian tail (or differentiating the analytic formula); the estimate uses positivity of Re w. Hence erfc(sqrt(b) r)=2−erfc(−sqrt(b) r) tends to 2 on that ray, and (Z_b^G) grows exponentially in (boperatorname{Re}q). In contrast any (F(p)=R_0+int dmu(t)/(p+t)), (muge0), with (int dmu/(1+t)<infty), is uniformly bounded along any fixed ray separated from the negative axis for |p|≥1, by (|p+t|^{-1}le C/(1+t)). Thus exact agreement on any open imaginary-frequency interval (or right-half-plane segment) contradicts analytic continuation and the ray bound. No assumption that an instrument measures that continued ray is needed for the structural claim.

## 2. Exponentially close passive alternative for broad spots

For 0≤a≤1/4 each integrand is a positive relaxation plus constant by the single-mode theorem. Keep only that part of the mixture, and replace the remaining tail by its high-frequency constant one with weight (int_{1/4}^infty b e^{-ba}da=e^{-b/4}). This gives an admissible positive relaxation plus the same contact constant. On any fixed compact positive-frequency band, (|Z_a(iω)-1|) for a≥1/4 is uniformly bounded: the imaginary part of the squared denominator equals ω, while near ω=0 its real part is at least a-ω² bounded away from zero. Thus the difference below the tail integral is at most C e^-b/4 uniformly on the band. The passive comparison is a positive spectrum and can itself be approximated by ordinary finite positive RC mixtures on compact bands bounded away from zero; the sharp spectral equivalence is not claimed for finite hardware.

## 3. Exponential, not faster-than-all-exponentials, separation in a fixed band

Take a closed nontrivial subinterval J of the observed positive imaginary axis, away from zero, and fixed target (p_*=-2+i/4). Choose a fixed bounded domain in the upper half-plane containing J and p_* compactly. Remove J as a slit, keeping the component containing p_* (one may use a rectangle around both). The harmonic measure α of the slit at p_* is a fixed positive number.

If a passive F fits the band to error δ≤1, its magnitude at one reference iω_0∈J is uniformly bounded for b≥1. This is true for the Gaussian response there since the Cattaneo integrand has denominator bounded below by sqrt(ω_0), uniformly in a. Moreover the two quadratures of the passive F give
```
Re F(iω_0) − Im F(iω_0)
 = R_0+∫ (t+ω_0)/(t²+ω_0²) dμ(t)
 ≥ R_0+c∫ dμ(t)/(1+t).
```
Consequently F is bounded uniformly on the closure of the chosen upper-half-plane domain. The explicit erfc expression bounds (Z_b^G) there by (C e^{C b}): on fixed compact p sets use the elementary entire-function bound from integrating exp(−z²) on a straight segment. At p_* one has Re q>0, Re(−r)>0; the right-half-plane erfc bound shows the magnitude of (Z_b^G(p_*)) grows exponentially as b→∞. In particular (|Z_b^G(p_*)-F(p_*)|ge1) for all sufficiently large b, uniformly over the feasible F's.

Apply the two-constants theorem to the analytic difference on the slit domain, with boundary bound δ on the slit and (C e^{C b}) on the fixed outer boundary. It yields
```
1 ≤ |Z_b^G(p_*)−F(p_*)| ≤ δ^α (C e^(C b))^(1−α).
```
This forces δ≥c e^-C' b, proving the lower. The argument is a stability impossibility/comparison for a whole band under the ideal model, not a practical prescription to perform analytic continuation of noisy data. It neither asserts a universal optimum contact-substrate model nor estimates uncertainties in an actual optical setup.

## Replay

Run `python3 check.py | cmp - replay.txt`. It verifies the selected continuation point, the rational sector signs and the positive-measure weighting inequality used to bound passive comparators. The erfc identity and harmonic-measure argument supply the continuum results.
