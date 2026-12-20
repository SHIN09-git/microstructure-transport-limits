# Self-calibrating a post-sensor spatial blur with conserved dynamics and mixed harmonics

Research draft, author checked; no independent review or experiment.

The [pointwise intensity calibration](https://github.com/SHIN09-git/microstructure-transport-limits/tree/6a81f2b09555846a4033863f5b0f9dd67ecdbea8/spinodal-optical-conservation-calibration) leaves an unknown multiplicative factor if the camera blurs a calibration harmonic. Here the same conservation law and weak quadratic sensor response recover **absolute** multipliers of a static convolution **after** the pointwise sensor nonlinearity, for modes accessible by controlled preparations. This is not an arbitrary blind deconvolution algorithm or a fit to [phase-field image inversions](https://web.mit.edu/braatzgroup/Zhao_PhysRevLett_2020.pdf).

## Setup

Observed intensity is Y(x,t)=P*h(c(x,t)) on the periodic domain, with unknown unit-mass real convolution P and complex Fourier transfer p_j, p₀=1. The monotone sensor h is smooth and at the chosen m has h'(m)>0 and h''(m)≠0. The scalar concentration dynamics conserve mean and have real linear rates Λ_j there. Prepare small ± harmonic initial patterns with known spatial phases and relative signs, not necessarily calibrated absolute amplitudes. The series at the fixed snapshot times are assumed to have a controlled fourth-order remainder. Optical drift, blur before h and saturation-flat h are outside the model.

Use doubled complex Fourier coefficients for nonzero frequencies so a unit cos(jx) has coefficient 1. The leading observed first-harmonic ratio for a prepared j is exp(Λ_j t), independent of h'(m), input amplitude and p_j, provided p_j≠0. Use the antisymmetric ± signals for these ratios to cancel their leading even errors.

## Even and mixed transfers

For c(x,0)=m±ε a cos(kx) let S_k=h''(m) ε²a²/4. In the even ± average, the leading initial 2k coefficient is p_(2k) S_k, whereas the mean change from 0 to T is S_k[exp(2Λ_k T)−1]. Corrections to both are O(ε⁴): conservation cancels the mean's linear-in-c term, and unit-mass blur does not attenuate this remaining mean. Nonzero p_k and Λ_k allow S_k to be inferred from the measured first-harmonic time ratio and the mean shift, so the initial 2k coefficient yields the absolute p_(2k). The target p_(2k) may itself be zero. Phase conventions of the prepattern must be independently known to recover the blur's complex translation phase; observing amplitudes alone does not do so.

Prepare instead c(x,0)=m±ε[a cos(kx)+b cos(lx)] with k≠l, ab≠0 of known sign, and observable p_k,p_l. At two distinct positive times observe the mean differences
```
mean(Y(T_j))−mean(Y(0))
  = S_k[exp(2Λ_k T_j)−1]+S_l[exp(2Λ_l T_j)−1]+O(ε⁴),
S_l=h''(m) ε²b²/4 .
```
For distinct stable rates Λ_k,Λ_l this matrix is invertible: the ratio (1−exp(−c₁T))/(1−exp(−c₂T)) for distinct positive c₁,c₂ is strictly monotone, as c/(exp(cT)−1) strictly decreases with c. This determines both S independently of the two absolute amplitudes. Their sign equals sign(h''). The initial sum and difference harmonics before blur have the common cross coefficient
```
h''(m) ε² a b/2 = 2 sign(S_k) sign(ab) sqrt(|S_k S_l|).
```
Divide the corresponding even observed coefficients by this value to obtain p_(k+l) or p_|k−l|. Select a target that does not coincide with 2k or 2l, or separately subtract calibrated self-harmonic contributions. For example l=k+j with k>j gives a clean difference target j, if those reference modes are readable. Once one reference transfer is known independently of h, the pointwise mean-to-amplitude method recovers h up to affine concentration units. The spatial and temporal axes, reference phases and ± preparation do not emerge from the inversion itself.

## Errors and limitations

If both selected reference transfers and the eigenvalue denominators are bounded away from zero and the mean matrix is well-conditioned, even coefficients have O(ε⁴) bias. Bounded absolute snapshot errors δ give transfer error O(ε²+δ/ε²); time-ratio errors enter the O(ε²) mean terms multiplicatively and do not worsen that order under these conditions. Taking ε≈δ^(1/4) gives an O(sqrt δ) upper construction, not an instrument guarantee or minimax claim. Nearly equal rates and very small reference transfers can destroy practical sensitivity. This procedure identifies only the target frequencies for which suitable preparations and observable reference modes exist. If h is affine at the calibration state there is no generated signal to divide by; one needs another composition with nonlinear sensitivity or an external fiducial. No convolution shape, feasibility of a microscopic preparation, or journal tier is asserted.

Run `python3 check.py | cmp - replay.txt` with SymPy. It checks the conserved mean coefficients and initial mixed harmonics on a synthetic Fourier algebra, not images or a measured point-spread function.
