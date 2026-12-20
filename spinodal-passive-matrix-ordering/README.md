# Passive multicomponent spinodal readouts: exact trace recovery and a time-ordering obstruction

Research draft, author checked; no independent review or real measurement.

The [scalar two-time measurement](https://github.com/SHIN09-git/microstructure-transport-limits/tree/5d0821d162a2a687ba62ddcb13c61fd722a36d0e/spinodal-passive-two-time-covariance) recovers an integrated growth rate despite independent Cook noise, and the [full-matrix dispersion inverse](https://github.com/SHIN09-git/microstructure-transport-limits/tree/d541b8041cc07bf3bc09049df094297fec4bed4e/spinodal-multicomponent-linear-inverse) separates mobility/gradient/thermodynamic matrices from instantaneous linear data. A finite passive quench window is different: matrix propagation is time ordered. We give exact matrix and trace observables, and an explicit physical-coefficient alias showing why taking a matrix logarithm of two finite-window propagators does not in general integrate the actual constitutive matrices.

## Passive cross matrices and determinant

Let X_t be a centered vector of independent composition coordinates' Fourier amplitudes at a fixed nonzero q, with transition Φ(t,s) and innovations independent of past signal and detector errors. Let Y_t=G_t X_t+e_t with square invertible sensor mapping and independent centered measurement noises (their instantaneous covariance is arbitrary). For t>s>r write C_(t,r)=E[Y_t Y_r*], using conjugate transpose as appropriate. If S_r=E[X_r X_r*] is nonsingular, cancellation gives exactly
```
F_(t,s) = C_(t,r) C_(s,r)⁻¹ = G_t Φ(t,s) G_s⁻¹ .
```
Order matters. At an interior time the imaged signal covariance is V_s=F_(t,s)⁻¹ C_(t,s), hence noise covariance is E[Y_sY_s*]−V_s and the innovation image covariance is V_t−F V_s F*. These are population observations for registered modes with full species response, not scalar intensity-only data. Unknown static G determines a fixed similarity; unknown varying G_t complicates the instantaneous physical coefficients.

For generator L_q(u)=−s_q B(u)−s_q² A(u), s_q=|q|², the determinant is exact regardless of time ordering. By Liouville's formula,
```
log |det F_q(t,s)| =
log |det G_t| − log |det G_s|
−s_q ∫_s^t tr B(u)du − s_q² ∫_s^t tr A(u)du .
```
Thus *trace* integrals are identifiable from two nonzero modes with static invertible sensor mapping, even if each q has a different static map. Three modes suffice if time-varying gain is a common left factor across q, G_q(t)=D(t) G_q, because the determinant drift is a common intercept. As always, a zero transfer mode or singular initial covariance blocks this formula; ratio conditioning must be checked independently. Static and time-varying gains that are not separable in q and t need additional calibration.

## Why the entire matrix logarithm generally gives a different object

For a bounded generator on a short window of width T, Dyson expansion followed by log near identity gives
```
log Φ = ∫ L + (1/2)∫_(u>v) [L(u),L(v)] dv du + O(T³).
```
Indeed the second-order log term is the ordered quadratic integral minus half the square of the linear integral. The adjoint matrix orientation is material; only the trace of commutators is always zero. For constant or mutually commuting L, log in the real-spectrum local branch is exact in the appropriate metric. In general the rate bias from dividing by T is O(T) under only boundedness; with a uniformly Lipschitz-in-time L its leading commutator is O(T³) and the bound improves to O(T²). These estimates assume the small-window log exists and do not apply an arbitrary matrix-log branch to long, time-ordered movies.

## Exact two-mode alias with different averaged matrices

Take two independently imaged components, M=I and
```
A=diag(3,2),    B₀=[[4,1],[1,3]],    D=diag(1/4,−1/4).
```
Use B₁=B₀+D for the first half of a known window T and B₂=B₀−D for the second half, with the same A. All matrices are SPD and represent linearizations of quadratic free energies (piecewise prescribed quench). The averaged B is B₀, averaged A is A. At two prescribed distinct nonzero q values form the measured exact propagators Φ_q=exp(T L₂/2) exp(T L₁/2). Take their local matrix logs divided by T and solve the two matrix equations for one **constant** pair (A_eff,B_eff) that reproduces them exactly. It differs from the time averages:
```
A_eff = A − (T/4)[B₀,D] + O(T²),   B_eff = B₀ + O(T²).
```
Here [A,D]=0 and [B₀,D]≠0, so the first-order discrepancy is genuinely nonzero for small T. The sign follows the ordered product with the second-half exponential on the left.

This fitted constant pair is not unphysical. In 2D, the two linear symmetrizer equations for a symmetric S together with tr S=2 determine S uniquely near I: at T=0 their coefficient rank is full because distinct diagonal A and nondiagonal B₀ have no common invariant line. Thus for small T the exact S exists continuously, is positive definite, and SA_eff and SB_eff are symmetric SPD by continuity. Choose mobility S⁻¹, gradient matrix SA_eff and a quadratic free energy of Hessian SB_eff. The constant alternative reproduces both complete endpoint transition matrices exactly while assigning different average constitutive matrices. If desired choose zero process innovation in both models and equal starting covariance; then every joint endpoint covariance at the chosen modes also agrees. Intermediate time windows do distinguish these models in general. This example does not claim equality over all q or over all intermediate times. It proves the limits of fitting two finite passive propagators without knowing composition path or time-ordering structure. Both matched modes still have the same determinant, and the trace recovery above remains exact.

Run `python3 check.py | cmp - replay.txt` with SymPy for the exact nonzero commutator and symmetrizer rank check. The result does not infer a hidden-species calibration, correlated optical drift, or a journal tier.
