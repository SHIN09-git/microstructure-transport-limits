# Equal contact totals: an exact continuum of impedance-equivalent mixed conductors

Analytic note, author self-check. The same electroneutral, homogeneous two-rail model, unit area and frequency-independent resistive contacts are used as in the [unequal-total analysis](../miec-chemical-capacitance-alias/README.md) and [its full classification](../miec-proportional-contact-classification/README.md). We vary parameters within this reduced model; no electrode recipe, electrochemical experiment, or inverse result for arbitrary interfacial impedances is asserted.

## What is and is not recoverable

Suppose ionic and electronic **total contact lengths** agree, I=E=ℓ, and the two left contact lengths differ by a=ℓ_e^L−ℓ_i^L≠0. Then exact spectra over all thicknesses determine only a set of five invariants:
```
S=σ_i+σ_e,  ℓ,  {λ, ℓ−λ},
D=k a²/S²,  ρ=C/k,
k=σ_i σ_e/S,  λ=(σ_e/S)ℓ_i^L+(σ_i/S)ℓ_e^L .
```
In particular chemical capacitance and both partial conductivities need not be identifiable even when **all four actual contact resistances are strictly positive** and the chemical impedance is nonzero. Two DC thicknesses and one exact nonzero-frequency interval at one thickness suffice for the invariants via the exact idealized model; this is not a stable continuation claim. If a=0, the transfer is purely ohmic and chemical capacitance drops out entirely.

### Reduction

Let φ=(σ_i u_i+σ_e u_e)/S be the common potential, w=u_i−u_e, J total current. Then φ'=-J/S, and w''=sρ w. Let d=a/S. Eliminating the rail contact currents gives
```
w(0)−λ w'(0)=dJ;       w(H)+(ℓ−λ) w'(H)=dJ .
```
Since a≠0 and all resistances are nonnegative, 0<λ<ℓ. For W=w/(dJ), these are unit right-hand sides. The common electrode drop calculation yields
```
Z_H(s)= (H+ℓ)/S
       +D [(W(0)−1)/λ + (W(H)−1)/(ℓ−λ)] .
```
To verify this without dividing by an individual contact resistance, the rail currents are j_i=(σ_i/S)J−k w', j_e=(σ_e/S)J+k w'. At the left the parallel contact part of common drop is P_L J+(k d/λ) w(0); at the right it is P_R J+(k d/(ℓ−λ)) w(H), where P_L,P_R are the parallel resistances of each side's pair. From the DC formula Z_H(0)=(H+ℓ)/S and W_0=1, their sum is ℓ/S−D(1/λ+1/(ℓ−λ)). The displayed form follows. Its only bulk parameter in the chemical equation is ρ, so matching the invariants suffices for exact equality at every H and s.

### Recovering the invariants

Two different DC thicknesses yield S and ℓ. Let p=λ(ℓ−λ) and at any fixed H define
```
A = Z_H(0)−lim_(s→+∞) Z_H(s) = D ℓ/p;
L = −Z'_H(0)/H = ρ D;
B = lim_(s→+∞) sqrt(s)[Z_H(s)−Z_H(+∞)]
    = D (ℓ²−2p)/(p² sqrt(ρ)).
```
The first-slope identity follows from the previous energy derivative: w_0=a/(H+ℓ) is constant, and Z'=-Y'/Y². For the asymptotes, represent W as a sum of exponentials decaying from opposite ends. With κ=√(sρ) the diagonal coefficients are 1+κλ and 1+κ(ℓ−λ) and the cross terms exponentially vanish. Then κ W(0)→1/λ, κ W(H)→1/(ℓ−λ). This yields both high-frequency formulas. Eliminating gives
```
B sqrt(L) ℓ^(3/2) / A^(3/2) = (ℓ²−2p)/sqrt(p).
```
The right side is strictly decreasing for 0<p≤ℓ²/4, so p is unique. Hence D=A p/ℓ, ρ=L/D, and λ is determined up to reflection. DC and large-positive-real limits are analytic fingerprints of this reduced model, not required real-instrument frequency coverage.

### Exact range of hidden parameters

After choosing carrier labels so that a>0 and one of the reflected λ values, write f=σ_i/S, K=S D. Then
```
a = sqrt(K/[f(1−f)]),   C = ρ S f(1−f),
ℓ_i^L = λ−f a,         ℓ_e^L = λ+(1−f) a .
```
The right lengths are ℓ minus these. Feasible f values are exactly
```
K/[K+(ℓ−λ)²] ≤ f ≤ λ²/[λ²+K].
```
Necessity and sufficiency follow respectively from f a≤λ and (1−f)a≤ℓ−λ; the other side inequalities are automatic for positive a. Interior gives four strictly positive contact resistances. This is an exact interval of hidden partial conductivities in the chosen convention, and applying f↦ρS f(1−f) gives the allowed chemical capacitances. The range can be wide despite an exactly known spectrum. For a clean positive-contact example take S=ℓ=1, λ=1/2, ρ=1. First set f=1/2, a=2/5, left lengths (3/10,7/10), C=1/4. Second set f=1/5, a=1/2, left lengths (2/5,9/10), C=4/25. Both have D=1/25 and all contacts strictly positive, with identical **nontrivial** spectra at every thickness but different capacitance and conductivity split. This is not the ideal-side reflection ambiguity of the unequal-total case.

An independently calibrated signed net **DC** chemical storage Q_0=C a H/(H+ℓ) distinguishes different C in these families: its measured coefficient C a and the electrical first slope C a² give a and C (unless the mode is exactly silent). Identifying the carriers individually may still require a separate partial-current or independent transport readout. No spectroscopy or chemistry-dependent calibration is assumed available.

## Replay

`python3 check.py | cmp - replay.txt` verifies the interior-parameter degeneracy by the full two-rail analytic modal solve and by independent normalized-boundary algebra over several thicknesses/frequencies. The reciprocal coordinates and equal-invariant examples are exact rationals.
