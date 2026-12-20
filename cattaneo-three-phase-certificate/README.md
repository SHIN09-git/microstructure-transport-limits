# Phase-only thermal-wave discrimination: three samples suffice, but two can be insufficient

Research note, author checked, not peer reviewed. The [two-frequency complex certificate](../cattaneo-two-frequency-certificate/README.md) detects every above-threshold Cattaneo mode from two calibrated complex measurements. A phase-only instrument discards the relative quadrature amplitudes across frequencies. We show a sharp distinction: **three distinct calibrated phase readings always reject a positive-relaxation explanation for a supercritical collocated Cattaneo mode**, while there is a nonempty open supercritical parameter interval on which every pair of distinct phase readings is exactly matched by a passive single relaxation plus real contact. This does not apply to unknown additive phase offsets, arbitrary transfer geometries, a Gaussian beam averaging multiple lateral modes, or any of the raw thermoreflectance experiments motivating the model.

For a collocated impedance Z at positive ω with positive real part and negative imaginary part, put Ω=ω² and define its phase-only feature
```
H(Ω)= ω cot(−arg Z(iω)) = Re Z(iω) / [−Im Z(iω)/ω].
```
A common positive amplitude calibration cancels. In the formulas below a real nonnegative contact is allowed **as part of the passive response**, not as an unknown arbitrary phase correction.

## 1. Why passive phase-only H is concave

For a positive Stieltjes spectrum μ and real contact R≥0, write for complex z with Im z>0
```
B(z)=∫ dμ(t)/(z+t²),
A(z)=R+∫ t dμ(t)/(z+t²),     H(z)=A(z)/B(z).
```
These forms agree with the measured phase feature on the positive real z axis. If μ is nonzero, B has strictly negative imaginary part in the upper half-plane and is nonzero there. A direct symmetrization gives
```
Im(A conj B) = R Im(conj B)
 + (Im z)/2 ∬ (t−u)(t²−u²) dμ(t)dμ(u)
                    / (|z+t²|² |z+u²|²)  ≥ 0 .
```
The integrals are absolutely justified by ∫dμ/(1+t)<∞ and the fixed complex z. Thus H is a Pick function, analytic off the nonpositive real axis and nonnegative on the positive axis. Its Herglotz measure is supported on the nonpositive axis (analytic with real values across the positive axis), giving H'≥0 and H''≤0 there: each second derivative of 1/(t−z) with t≤0 is negative at z>0, and the remaining linear term has nonnegative slope. In particular H/Ω is nonincreasing, by concavity and the nonnegative limit at Ω↓0. If μ vanishes the phase is zero everywhere, and a single atom at t=0 with no real contact gives phase −π/2 everywhere; these degenerate cases pose no ambiguity for the comparison.

Two positive phase-feature values (H_1,H_2) at 0<Ω_1<Ω_2 can therefore be matched by some passive model only if the line joining them has nonnegative slope s_0 and intercept a_0. These two tests are also **sufficient**: choose t≥0 solving (t+s_0t^2=a_0), choose any positive branch weight w, and put R=w s_0 in (Z(p)=R+w/(p+t)). Its exact feature is (H(Ω)=t+(R/w)(t²+Ω)), the required affine line. Thus two phase readings can test these monotonicity conditions but cannot detect curvature without a third sample.

## 2. Cattaneo phase switches to strict convexity above threshold

Let A=4a>1 and t=x² where x=2 Re sqrt(a−ω²+iω), as in the complex two-frequency calculation. Then t decreases strictly from A to 1 with increasing Ω. When the imaginary part is negative (t<2), inversion of the rational R/B forms gives
```
Ω(t)=t(A−t)/[4(t−1)],
H(t)=t(t+A−2)/[2(t−1)(2−t)] .
```
Direct differentiation twice with respect to Ω gives
```
H_ΩΩ = −16(t−1)^3 P / [(t−2)^3 (A+t²−2t)^3],
P=2A²+A t³−6At+4A+t³−6t²+12t−8.
```
Put h=A−1>0, u=t−1∈(0,1). Then
```
P=2h² + h u³ + 3h(u²−u+1) + 2u³>0.
```
The remaining sign is positive because t<2 and (A+t^2-2t=(A-1)+(t-1)^2>0). Thus the Cattaneo phase feature is **strictly convex** wherever it has a negative imaginary part. That region is one interval in Ω, so any three distinct frequencies in it give a middle H below the chord, impossible for a passive relaxation. Frequencies outside it, if present in the three samples, already directly reject via positive imaginary part or a single zero phase with nonzero negative phase elsewhere; a nonzero positive relaxation has strictly negative imaginary part at every positive frequency, and a pure real contact is zero phase at all. At the exact threshold A=1, Z is a real contact plus one relaxation and H is affine.

## 3. A supercritical interval where no pair of phases can reject

Write q(Ω)=1/H(Ω). The nonnegative line slope/intercept conditions of §1 are equivalent to q nonincreasing and Ωq nondecreasing between the two frequencies. For all 1<A≤sqrt(5)−1 (equivalently 1/4<a≤(sqrt(5)−1)/4), (1<t<A<2), and
```
q(t) = 2(t−1)(2−t)/[t(t+A−2)],
Ω q(t)=(A−t)(2−t)/[2(t+A−2)].
```
The sign of dq/dt is opposite to (G(t)=(A+1)t²−4t+4−2A). This increasing G on [1,A] has G(A)=(A−1)(A²+2A−4)≤0 in the stated interval. The sign of d(Ωq)/dt is that of (J(t)=-A²+2At−2A+t²−4t+4). Its maximum on [1,A] is J(A)=2(A−1)(A−2)<0. Since t decreases with Ω, both passive two-phase conditions hold **for every pair**. Nevertheless every three phases fail concavity as above; the required single-relaxation alternative can depend on which pair was chosen.

Example: take a=17/64, dimensionless frequencies 1/2,1,2. Exact rational root enclosures certify that the chord value minus the center feature exceeds 0.021, while the sine of each actual positive phase lag exceeds 0.215. If each phase lag is measured within 1/5000 rad, its perturbed sine stays above 0.214 and (|dH/darphi|=omega/sin^2arphi) bounds each feature error below 0.009. The chord gap stays positive under these errors. This is an ideal phase error illustration in the model, not a specification for a thermoreflectance instrument.

## Replay

With Python 3 and SymPy, run `python3 check.py | cmp - replay.txt`. It checks the exact derivatives and positivity factorization and the three-phase chord and angular error using rational square-root enclosures. No raw experiment is used.
