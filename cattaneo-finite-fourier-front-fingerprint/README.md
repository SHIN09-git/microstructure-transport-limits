# Finite Fourier coatings cannot cancel the nonreal thermal-wave branch points

Research note, author checked, not peer reviewed. This extends the [collocated modal thermal-wave threshold](../cattaneo-collocated-stieltjes-threshold/README.md) to a mathematically ideal coated half-space. A finite, possibly unknown **classical Fourier** front may attenuate the signal strongly but cannot remove the nonreal branch points of one supercritical homogeneous Cattaneo substrate mode. For a calibrated simple front we give the exact attenuation of differences and its exponentially expensive inversion. This is for a resolved lateral Fourier mode with a temperature/heat-flux port, not arbitrary spot mixtures, optical transducer fits, nonlinear kinetics or a reanalysis of real data.

## 1. Unknown finite classical front preserves the spectral fingerprint

At fixed calibrated lateral wavenumber ξ≠0, suppose the substrate is homogeneous Cattaneo with τ>0 and D=k/C>0, supercritical \(D\tau\xi^2>1/4\). Its dimensional impedance \(Z_\mathrm{sub}(s)\) has nonreal square-root branch points
```
s_± = −1/(2τ) ± i sqrt(D ξ²/τ − 1/(4τ²)).
```
At either root the local singularity is `const / sqrt(s−s_*)` with nonzero constant, as the numerator 1+τs_* does not vanish.

A finite classical Fourier front acts by a Möbius map on the substrate impedance,
```
Z_in = (A(s) Z_sub+B(s))/(C(s) Z_sub+D(s)),
A D−B C=1.
```
Here A,B,C,D are entire in s. Indeed normal transfer at fixed ξ solves a first-order 2×2 system for temperature and oriented flux with integrable coefficients across a **finite** thickness, affine in s and with zero trace; the Volterra series converges locally uniformly in s and the determinant stays one. Bounded positive depth conductivity, finite heat capacity, in-plane Fourier conductivity and a finite number of ideal contact resistances or shunt surface capacities satisfy this description (their transfer matrices have entire entries and determinant one). This argument has no inverse assumption on the unknown front shape.

At s_* let h=s−s_*. If C(s_*)≠0, expand the Möbius formula at large Z_sub. The input has finite leading A(s_*)/C(s_*), but its next term is a nonzero multiple of sqrt(h), since the coefficient multiplying 1/Z_sub is \((B C-A D)/C^2=-1/C^2\). If C(s_*)=0 then D(s_*) and A(s_*) are nonzero by the unit determinant; \(C Z_\mathrm{sub}=O(\sqrt h)\) while the numerator retains the \(1/\sqrt h\) singularity. Thus no finite front of this class can turn either local branch point into a removable singularity or mere pole. Away from the substrate branch points the front adds at most meromorphic singularities, not new nonreal branch points, since its coefficients are entire.

Consequently any exact open-band input impedance curve in this model fixes the two branch locations by analytic continuation, irrespective of the unknown finite Fourier front. Their real and imaginary parts determine τ and D at known ξ. It also cannot exactly agree with any wholly self-adjoint passive Fourier/RC scalar port, whose impedance is analytic off the nonpositive real axis by the [spectral representation](../cattaneo-collocated-stieltjes-threshold/README.md). Analytic continuation is a uniqueness tool, not a stable estimate from noisy measured data. If non-Fourier layers or arbitrary non-Fourier contact dynamics are allowed in the front, this inference does not locate the branch mechanism uniquely. Below the substrate threshold this nonreal fingerprint is absent, not evidence by itself that the material is Fourier.

## 2. Exact attenuation for one known homogeneous front

For a homogeneous Fourier front of thickness d and positive k_f,C_f (in-plane isotropy here), put
```
α = sqrt(ξ²+s C_f/k_f),   z_f=1/(k_f α),   t=tanh(α d).
```
The decay branch has Re α>0 at the nonzero measured imaginary frequencies. A substrate impedance Z is seen as
```
M_d(Z)=(Z+z_f t)/(1+(Z/z_f)t).
```
Direct subtraction for two possible loads gives
```
M_d(Z_1)−M_d(Z_2) =
  sech²(α d) (Z_1−Z_2)
  / [(1+(Z_1/z_f)t)(1+(Z_2/z_f)t)].
```
At any fixed compact positive-frequency band and over a bounded admissible set of loads with Re Z≥0, the denominators are bounded above and bounded away from zero uniformly as d grows: t→1 exponentially and Re z_f is bounded positively away from zero on the band, so \(|Z+z_f|\ge\operatorname{Re}z_f\). Consequently the separate-frequency sensitivity to load discrepancies is comparable to exp(−2d Re α), with constants that do not grow with d. This is an exact matching attenuation and conditioning order, not merely the depth decay of a trial field.

If the front is independently calibrated, de-embedding can recover the two complex load readings needed in the [two-frequency discriminator](../cattaneo-two-frequency-certificate/README.md), but an observed error must be multiplied by order exp(2d Re α) at each frequency, within the local denominator-controlled class. For a fixed pair of loads with different substrate signatures the measured spectra conversely become exponentially close through this front. Thus the mathematical branch indicator survives unknown finite stratification exactly while any fixed error tolerance can hide it experimentally. This does not license recovering a buried branch through an arbitrary spot average.

## Replay

With Python 3 and SymPy, run `python3 check.py | cmp - replay.txt`. It verifies the branch location and parameter identities, the leading Möbius branch coefficient and the exact finite-layer difference formula. No raw data or optical instrument is fitted.
