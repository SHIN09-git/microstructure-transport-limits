# Finite-contrast hydrostatic stiffness versus Stokes permeability

Author-side self-checked analysis, not peer reviewed or experimentally calibrated. This extends the [solid–void cross-property theorem](../elastic-hs-stokes-cross-property/README.md) to a **separate elastic test on the same partition with a softer second phase**. The Stokes problem is still posed in that geometric pore mask with no slip on the skeleton; the bounds do not model fluid flowing through an elastic solid filling the pore, simultaneous poroelastic loading, or compliance of a deformed cell. The hydrostatic translation endpoint is classical; compare [Gibiansky–Torquato's distinction between fluid-filled and dry elastic tests](https://doi.org/10.1029/98JB02340).

## Result

A periodic cubic unit cell has solid S (fraction s) and pore P (fraction φ=1−s). For the independent elastic test assign positive isotropic phase moduli B_s>B_p>0 and G_s>G_p>0. Define hydrostatic compliance q by minimum ∫σ:C⁻¹:σ at periodic symmetric div-free stress with mean I, with no 1/2 factor. The stress may now be nonzero in both phases. Set
```
t=d/[2G_s(d−1)],   c_j=1/B_j+t,
C=(s/c_s+φ/c_p)^(-1),   q_HS=C−t,
p_P*=C/c_p,   a=1/(2G_p)−1/(2G_s),   δ=q−q_HS,
L_P=max((d−1)²/a, d/c_p).
```
Both strict contrasts matter: p_P*<1 and a>0. With geometric Stokes K measured in units of the cell-length squared, one general anisotropic bound is
```
K ⪯ δ [2G_s(d−1)² + L_P/s] I / [4π²(1−p_P*)²] .
```
If K=kI, let λ₁=4π² and λ_*=λ₁ in general, or λ_*=8π² when the phase geometry has actual signed-permutation cubic symmetry. For k>0,
```
δ ≥ d(1−p_P*)² k /
    { [2G_s(d−1)²/λ_*] [1−λ₁ d s k/((d−1)φ)] + L_P/(λ₁ s) } .
```
This can be read as an explicit stiffness deficit required for a prescribed geometric permeability. At the elastic endpoint δ=0, no Stokes permeability is possible under both strict contrasts. The constants are sufficient, not claimed sharp. As B_p,G_p→0 the nonlinear scalar formula reduces to the previous exact solid–void bound. The general anisotropic inequality here is not the strongest void-limit matrix bound because it uses coarse tensor norms.

## Proof

Write p=tr σ/d and τ=σ−pI for the minimizing stress, and as before let R be the zero-mean symmetric traceless divergence-free Fourier residual after subtracting the minimum-norm deviator −d/(d−1) [∇²w−(p−1)I/d], with Δw=p−1. Split the deviatoric compliance using G_s as reference, and minimize the weighted pressure norm at mean one. The pressure minimizer p_*=C/c_j in each phase yields the exact identity
```
δ = ∫ c_j |p−p_*|² + ||R||²/(2G_s) + a||τ||²_P .
```
The endpoint q_HS is the usual hydrostatic translation bound in the ordered case. This identity records residual information; the named endpoint alone is not our novelty.

For any admissible velocity u, div u=0 and u vanishes in S, so ∫∇²w u=0. Substitution of the stress decomposition on P gives
```
(1−p_P*) mean(u)
 = (d−1)∫ R u − (d−1)∫_P τ u + ∫_P (p−p_*) u .
```
For a fixed loading f, apply a single weighted Cauchy–Schwarz inequality, using the three terms in the δ identity. The traceless part and trace of f⊗u are orthogonal, so the two pore terms together cost at most L_P |f|² ||u||². The R term pairs only with mean-zero, transverse traceless symmetric Fourier components. Use ||u||²≤||∇u||²/(λ₁ s), since u is supported on fraction φ, and the periodic mean-zero Poincaré bound for the R pairing. Taking the ratio by the Stokes energy gives the first formula.

For K=kI collect the d unit-force solutions as U. Then ∫U=kI, ∫|∇U|²=d k. The R part pairs with the projection of U into transverse traceless symmetric matrices in the residual shells. Its squared norm is at most [d k−λ₁ d² k² s/((d−1)φ)]/λ_*: the nonzero trace modes consume at least λ₁/(d−1) times their squared L² trace, and support of tr U in the pore gives variance ≥d² k² s/φ. Under true cubic geometry the residual vanishes in the first axial Fourier shell, exactly as in the solid–void proof, because its uniquely determined stress transform is covariant. The two pore terms cost at most L_P||U||²≤L_P d k/(λ₁ s); take the trace of the pairing identity and use δ once for all three residuals. Rearranging gives the nonlinear bound. Its term in square brackets is nonnegative by the same trace-energy budget, and the pore term is positive. In the void parameter limit p_P*→0 and L_P→0, recovering the previous scalar result.

## Why neither contrast can simply be dropped

If B_p=B_s then the constant hydrostatic σ=I attains q_HS in every geometry, regardless of different shear moduli. If G_p=G_s, take p=p_* and the minimum-norm Fourier deviator above with R=0. It gives a stress with the right mean and divergence and attains q_HS in every geometry. There is no soft-phase shear residual penalty in this second case. A prescribed pore mask may be a wrapped open channel in either case, so its geometric K can be strictly positive. Thus a conclusion of zero transport at elastic endpoint equality requires both contrasts or an additional prior. These are exact degeneracies, not small-contrast heuristics.

Run `python3 check.py | cmp - replay.txt`. The rational example uses equal volume fractions, B_s=G_s=1, B_p=1/5 and G_p=1/10 and checks the small-k slope and both degeneracies. No original experimental measurements are used.
