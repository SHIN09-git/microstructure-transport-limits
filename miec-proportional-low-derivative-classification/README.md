# Three low-frequency derivatives classify proportional mixed-conductor contacts

Analytic note, author self-check. In the restricted homogeneous, electroneutral two-rail model of the [capacitance alias](../miec-chemical-capacitance-alias/README.md), the [previous classification](../miec-proportional-contact-classification/README.md) used a high-positive-real-frequency fingerprint. This note replaces that step by three exact **DC derivatives at one thickness**. The effective parameters are allowed to be aliased by a constant series resistance as in the [series-resistance analysis](../miec-unknown-series-resistance-alias/README.md); adding such a constant does not affect any of the derivatives used here. The result concerns Taylor coefficients of the idealized transfer, not well-conditioned numerical differentiation of noisy spectra.

## Setup and result

Write Σ=σ_i+σ_e, k=σ_iσ_e/Σ, ρ=C/k. The weighted total contact length is Λ=(σ_e/Σ)I+(σ_i/Σ)E, with I≠E, and d=sqrt(k)(I−E)/Σ is nonzero. Assume both rails split their resistance lengths in the same proportion θ at the left, 1−θ at the right, for θ∈[0,1]. Provided Λ and d² are known from the DC thickness series, the first three nonconstant Taylor coefficients of the **impedance** at any one H>0 determine (ρ,θ) up to reflection θ↔1−θ and the existing factor-four ideal-vs-symmetric ambiguity. In contrast, the first two coefficients across *all* H generally leave an additional two-point ambiguity even when both sides have positive resistances on both rails. Basic DC parameter reconstruction is separate: even if the real series resistance is unknown, four distinct DC thickness values determine the rational curve Z_H(0)=H/Σ+constant−d²/(H+Λ), by the degree-three cross-multiplication argument with a nonzero residue.

## Variational moments

Normalize the chemical mode by W=sqrt(k)(u_i−u_e)/J using total current J. At DC W0(x)=d(x−θ H)/(H+Λ). Let G be the inverse of −∂² on [0,H] with homogeneous Robin lengths θΛ and (1−θ)Λ (a zero length means Dirichlet). The difference W_s−W0 has those homogeneous conditions; V=(I+sρ G)^−1 gives W_s=V W0. Subtracting the two boundary bilinear forms, or integrating by parts using their preset inhomogeneous terms, yields
```
Z(s)−Z(0)=−sρ ∫ W0 W_s dx,
(-1)^j Z^(j)(0)/j! = ρ^j <W0,G^(j−1) W0>,     j≥1.
```
In particular this equality also holds with an ideal side, where W0 vanishes at that endpoint and the homogeneous domain is Dirichlet there.

Put r=Λ/H, u=x/H, z=(θ−1/2)² and x_*=(z+1/12)^−1∈[3,12]. Use the dimensionless Robin Green G_r on [0,1] with lengths θr,(1−θ)r and v(u)=u−θ. Define
```
A_j = (-1)^j Z^(j)(0) (H+Λ)² / (j! d² H^(2j+1)) = ρ^j J_j,
J_j = <v,G_r^(j−1) v>.
```
The first moment is J1=z+1/12=1/x_*. To compute the second two moments explicitly, the single quadratic-boundary solve p=G_r v is the cubic
```
p(u)=−u³/6+θu²/2+αu+θrα,
α=[1/6−θ/2+(1−θ)r(1/2−θ)]/(1+r).
```
Then J2=∫vp, J3=∫p². Exact polynomial integration gives
```
A2/A1²=(5r+1)[x_*/12−x_*²/180]−r²/(1+r).
```
Thus all second derivatives across thicknesses see only the same quadratic in x_*. Beyond the fixed point x_*=15/2, the companion candidate is x'*=15−x_*. Both are always in [3,12]. Choosing ρ'=ρ x'_*/x_* holds A1 fixed; these two models have identical DC, first and second derivative data for all H. Interior x_*≠15/2 gives strictly positive contact lengths on both sides when the rail totals are both positive. For example x_*=6 and x'_*=9 give genuinely different θ values (not mirror splits) and a 3/2 ratio of inferred ρ, invisible to these sensitivities.

The third derivative compares the two candidates by the following exact remainder, from ∫p²:
```
x_*³ J3(x_*)−x'_*³ J3(x'_*)
 = (12−x_*)(x_*−3)(2x_*−15)(14r²+7r+1)/1512.
```
For completeness, (1+r)² J3 as a polynomial in z equals
```
r^4 z^3
 + (-r^4/2 - 5r^3/6 - r²/12) z²
 + (r^4/16 + 5r^3/24 + 7r²/30 + 3r/40 + 1/120) z
 + 17r²/20160 + r/3360 + 1/30240.
```
No H-dependent cancellation is possible: 14r²+7r+1>0. Interior distinct candidates are separated at **any** H. At the only distinct exceptions x_*=3 and12, z=1/4 and0, corresponding to one ideal side versus two equal half-contacts and the factor-four ρ change. The earlier exact reflection/rescaling proof shows all Taylor coefficients agree for that pair. This classifies the proportional contact case using local derivatives only; it does not identify a physical carrier split within an allowed unknown series-resistance continuum.

## Reproduce

`python3 check.py | cmp - replay.txt` integrates rational polynomials directly, checks first/second equalities and third separation at two interior complements for four choices of r, and verifies the endpoint exact low-order cancellation. The symbolic formulas above carry the proof at arbitrary H and physical parameters.
