# Classification of the proportional-contact exception in MIEC impedance

Analytic follow-up to the [chemical-capacitance alias](../miec-chemical-capacitance-alias/README.md), with identical linear electroneutral two-rail and resistive-contact assumptions, unit cross-section, and no displacement, space-charge or electrode capacitive current. This clarifies what the exact spectra identify in the exceptional case. The positive-real large-frequency limit is an analytic fingerprint of the **reduced model**, not an instruction to operate a real instrument where that model breaks down.

## Statement

With unequal rail contact totals I≠E and fixed-in-thickness parameters, exact admittance curves at four positive thicknesses determine both partial conductivities, both contact splits and bulk chemical capacitance up to rail swap and reflection, with **one additional possible ambiguity**: a cell with all contact resistances at one end and capacitance C0, versus equal halves at both ends and capacitance 4C0. This classification concerns the restricted model. For each curve, an exact open nonzero frequency interval determines the analytic response near DC and positive real frequency by continuation; no noisy analytic continuation claim is made. In particular if both ends are known to have nonzero resistive length on at least one rail, the additional ambiguity does not occur.

The preceding note treats the generic case b=Iℓ_e^L−Eℓ_i^L≠0 using four DC values and three thickness derivatives. DC separately fixes the unlabeled I,E, σ_i,σ_e. The constant term of the first-slope quadratic vanishes iff b=0. Here analyze b=0: then for a unique θ in [0,1] both rails split as ℓ_j^L=θℓ_j and ℓ_j^R=(1−θ)ℓ_j, including when one total length is zero. The low-frequency observable fixes C[(θ−1/2)²+1/12]. It remains to specify a distinct exact quantity.

## Positive-real high-frequency fingerprint

Define
```
S=σ_i+σ_e,     k=σ_i σ_e/S,
R_i=I/σ_i,    R_e=E/σ_e,
P=R_i R_e/(R_i+R_e),   L=k(R_i+R_e)>0,
d=(I−E)/(S L) ≠0.
```
For each fixed H and the positive-real Laplace variable s, the high-frequency impedance has the limit
```
Z_inf = H/S + P,
lim_(s→+∞) sqrt(s) [Z_H(s)−Z_inf]
     = n_a k d² sqrt(k/C),
```
where n_a=2 if 0<θ<1 and n_a=1 for θ=0 or 1. A side is active if the sum of its two contact resistances is positive; this permits one individual rail to be ideally reversible on both ends.

**Derivation.** Weighted common potential φ=(σ_i u_i+σ_e u_e)/S obeys φ'=-J/S, where J is total positive-left-to-right current for a unit drop. Chemical difference w=u_i−u_e satisfies w''=κ² w with κ=√(s C/k). At an active left side the two contact equations yield
```
-w'(0)+[1/(θL)]w(0) = -d J.
```
At an active right side they give
```
 w'(H)+[1/((1−θ)L)]w(H) = d J.
```
An ideal side has w=0 exactly. Eliminating the rail currents at the contacts gives the common drop
```
Z_H(s)=1/J=H/S+P+k d [w(H)−w(0)]/J .
```
For example the left drop is θP J−k d w(0), also valid in the ideal limit because w(0)=0 there; the right drop is (1−θ)P J+k d w(H). These identities follow by taking the weighted sum/difference of the two resistor drops and do not require either individual contact resistance to be nonzero. Write w=A exp(−κx)+B exp(−κ(H−x)). With two active sides, the first and second Robin rows after dividing the coefficients by κ approach diagonal identity, off-diagonals exponentially vanish; thus κ A/J→−d and κ B/J→d. With an ideal side the associated amplitude is minus the opposite amplitude times exp(−κH), so only the active end contributes. Inserting the limits gives the fingerprint above. This argument keeps fixed positive H and fixed contacts as s→∞; it is not uniform as θ approaches the endpoints.

## Exhaustion of the model aliases

Two generic b≠0 models with equal spectra are already equivalent by the DC and first-slope algebra. A generic model cannot match one with b=0 because the thickness-polynomial constant term would disagree. For two proportional cases with the same number n_a of active ends, the high-frequency quantity fixes C and the low-frequency quantity fixes θ up to θ↔1−θ. If the numbers differ, high-frequency equality forces C_both=4C_one. A one-sided split has (θ−1/2)²+1/12=1/3; low-frequency equality then forces (θ_both−1/2)²=0. That precise asymmetric/symmetric pair is the existing reflection/rescaling identity, so the necessary difference is also sufficient. This is not a classification for equal totals, unknown bulk heterogeneity, or contacts with arbitrary frequency dependence.

## Replay

`python3 check.py | cmp - replay.txt` verifies the stable large-real-s endpoint asymptotes without growing hyperbolic exponentials and checks the cross-class exact alias at moderate s. Values serve as checks of the analytic result, not independent chemical-capacitance measurements.
