# Length–temperature sweeps distinguish two serial waiting mechanisms in a restricted disconnection model

Research draft, author checked, no experiment or independent review.

[Thomas and Trelewicz (2026)](https://doi.org/10.1016/j.actamat.2026.122093) contrast motion limited by nucleation with motion limited by disconnection migration and defect accumulation on the same grain boundary. The question here is narrower: after separating an **effective mode weight** by [mixed-drive measurements](https://github.com/SHIN09-git/microstructure-transport-limits/tree/296ac983bd4a0aa0a36ba59a5efba176d6e20cd7/disconnection-mixed-drive-identification), when could a length and temperature series in principle distinguish two waiting contributions? Independent serial waits and the length laws below are hypotheses to test, not a fit to that atomistic paper or a claim its actual intervals follow these formulas.

## Forward hypothesis and a negative result

For one fixed mode and fixed calibrated drive regime let reciprocal weight
```
R(L,β) = U+V
       = a L^(−p) exp(β E_n) + b L^q exp(β E_g),
a,b,p,q>0,   β=(k_BT)^−1,
```
with activation energies fixed (one may impose nonnegative values). This could represent a nucleation wait that falls with available sites as L grows and a travel wait increasing with distance. No detailed statistical distribution of the waits is assumed beyond their mean sum; the subscripts are justified only if the opposite powers of length are separately physically warranted. Changes of elasticity, boundary thickness, mechanism identity, and driving-force dependence with L are excluded from this test. A power of L is meaningful only relative to a fixed reference unit.

At a **single** L, even exact continuous β data determine at most two exponent–prefactor pairs up to permutation when their energies differ, or a single combined rate when energies coincide. This follows from ordinary exponential independence, and any swap can be absorbed into positive a,b at that fixed L. Thus a successful two-barrier Arrhenius fit by itself cannot tag the mechanisms. The observed logarithmic slope and curvature obey
```
(ln R)_β = [U E_n+V E_g]/(U+V),
(ln R)_ββ = U V (E_n−E_g)^2/(U+V)^2.
```
The slope may be almost a single straight line either because a mechanism dominates or because the barriers are close. At a calibrated crossover U=V, the slope is the midpoint and curvature is the maximal (E_n−E_g)²/4; the crossover length is (a/b)^(1/(p+q)) exp[β(E_n−E_g)/(p+q)]. Positive curvature here refers to ln reciprocal rate, not ln rate.

## If exponents are known

At each of two distinct β values take data at two distinct lengths. The 2×2 system in U/L^(−p) and V/L^q is invertible since the ratio L^(p+q) is strictly monotone. This recovers positive a exp(βE_n) and b exp(βE_g), then two logarithmic ratios recover the labeled activation energies. Same-energy mechanisms are permitted and still separated by size. Incompatible signs or inconsistent power laws reject the model; they do not establish an alternative atomistic mechanism.

## If both length exponents are unknown

Use lengths L_i=L₀ h^i with h>1. At each β_j the sequence of reciprocal weights is
```
R_ij = A_j r^i+B_j s^i,   r=h^(−p)<1<s=h^q,
A_j=a L₀^(−p) exp(β_j E_n),    B_j=b L₀^q exp(β_j E_g).
```
With 3 lengths (i=0,1,2) and 2 distinct temperatures, solve the two equations
```
R_2j − u R_1j + v R_0j=0,   j=0,1.
```
For distinct barriers, the 2×2 determinant is nonzero: up to sign it is (r−s)(A₀B₁−A₁B₀). The latter is nonzero by positive amplitudes and distinct exponentials at two distinct β. The roots of x²−u x+v give r,s and label the two waits by their location relative to one. Solve positive coefficients at each β from the first two i and then recover energies, prefactors and powers. These six exact scalar weights need not be raw experiments; in a multimode sample the assumed mode separation and temperature matching are additional steps.

If barriers coincide, those two temperature columns are proportional and the 3×2 method cannot generally recover two unknown powers. For example a single three-point positive sequence has three moments of a two-node positive measure; its one-parameter moment family can be obtained by varying one root r below the measured mean and solving the other root and weights; nearby r,s still straddle 1 if the original did. Four consecutive lengths at one β recover the recurrence by two overlapping equations with determinant R₀R₂−R₁²=A B(r−s)²>0, no barrier-gap factor. Two lengths at a second β then recover both energies. This 4+2 design remains well conditioned relative to a barrier collision if r,s remain separated and the contributions are bounded away from zero. Roots close to one or weak contributions still hurt precision. Four-plus-two is a sufficient design, not an optimum given arbitrary experimental constraints.

## Overdetermined checks and more than two waits

Under the same serial ansatz k waits with distinct real length powers and distinct activation energies give a sum of k products of exponentials in log L and β. On equally spaced log lengths and β values, k+1 lengths by k temperatures suffice: the k coefficient columns are independent by Vandermonde in exp(Δβ E_i), and the k×k matrix of the first k length positions is independent by Vandermonde in exp(p_i Δlog L). Solving the common order-k recurrence recovers its characteristic roots and hence length powers, followed by temperature fits. Duplicate E destroy that particular matrix pencil, not necessarily identifiability from more length samples. Repeated length powers require extra modeling to distinguish labels. No necessity of this grid or numerical stability at small spectral gaps is claimed.

The model can be challenged with extra lengths or temperatures: all reciprocal-weight columns must satisfy the same recurrence in log size, all recovered amplitudes must be positive, and their logarithms must each be affine in β. These are falsifiable restrictions, but passing them is not sufficient evidence that the interpreted processes are nucleation and glide rather than a different serial mechanism. If mode identity changes with T or forcing, the comparison fails before taking logarithms.

Run `python3 check.py | cmp - replay.txt` for exact rational reconstruction of the symbolic-grid recurrence in both separated- and coincident-barrier cases. No real lifetimes, waiting-time scatter or actual specimen parameters are estimated.
