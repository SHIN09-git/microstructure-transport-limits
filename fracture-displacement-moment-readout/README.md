# Recovering a Mode III contour value from displacement moments, without differentiating noisy traces

Author-checked mathematical draft; no independent review or experiment.

The [elastic-strain ambiguity](https://github.com/SHIN09-git/microstructure-transport-limits/tree/6c93fbacde6ca7f19004ab4b6f401d2c70642c57/fracture-elastic-strain-j-threshold) permits equal whole elastic-field data and even equal crack-face displacement traces with different conventional contour values. Motivated by [Koko et al.'s distinction between elastic strain and displacement readouts](https://doi.org/10.1016/j.actamat.2025.121818), we show exactly what interior displacement observations suffice for one ideal Mode III reference. This treats the mixed elastic-energy/total-displacement contour expression, not the physical driving force in a model with an independently evolving eigenstrain.

## Exact log-annular readout

Fix the slit domain and a known elastic field from u₀=A sqrt(r) sin(θ/2), A≠0, of shear modulus μ. Write w=u−u₀ for the unknown compatible displacement addition, with eigen-shear ∇w so the reference stress is unchanged. Set
```
g_m(r)= r^(−1/2) ∫_(-π)^π w(r,θ) sin(m θ) dθ,     m=1/2,3/2 .
```
For sufficiently regular annular readouts, where ∂_x w=cosθ w_r−r^(-1)sinθ w_θ and the arc traction is μA sin(θ/2)/(2 sqrt r), the exact shift of the conventional contour is
```
J_u(r)−J₀ = −(μA/2) [ (r/2)(g'_(3/2)−g'_(1/2))
                                + g_(3/2)−(1/2)g_(1/2) ].
```
This follows from integration by parts in θ (sinθ gives zero endpoint terms), using sin(θ/2)cosθ=(sin(3θ/2)−sin(θ/2))/2 and ∂_θ[sin(θ/2)sinθ]=(3 sin(3θ/2)−sin(θ/2))/4. The formula also applies a.e. on a fixed annulus for appropriate Sobolev displacement traces, with radial moments interpreted as absolutely continuous.

Average over a≤r≤b with dr/r normalized by T=log(b/a). The derivative integrates to `[(g_(3/2)−g_(1/2))(b)−(g_(3/2)−g_(1/2))(a)]/(2T)`. Hence the normalized average is determined by the spatial weighted moment g_(3/2)−g_(1/2)/2 integrated in log radius, and the indicated two endpoint angular moments. This avoids differentiating noisy displacement gradients. If both scaled angular moments are bounded near the tip and J_u has a near-tip limit, taking long log-annuli in a shrinking neighborhood makes the endpoint term vanish. In this limit the single weighted angular moment's average determines J. Neither half-frequency component can casually be discarded: perturbations w=α sqrt(r) f(θ) with f=sin(3θ/2)+sin(5θ/2) can leave g_(1/2) and both crack faces unchanged while changing J; f=sin(θ/2)+sin(7θ/2) does the analogous job while leaving g_(3/2) unchanged. These assertions use exact orthogonality of the half-integer sines on the slit arc. A radial cutoff keeps the exterior displacements unchanged.

## Sharp displacement-noise rate under a near-tip contour modulus

Suppose the stress and A are known exactly, |J_u(r)−J_*|≤C r^η for fixed η>0 and all sufficiently small radii, and total displacement may be read with deterministic absolute error at most δ uniformly throughout the neighborhood. Equivalently, assume access to the specified angular/radial moments with error induced by such a bound and known angular and radial coordinates. Then the optimal uniform uncertainty order in J_* is
```
δ^(η/(η+1/2)).
```
Constants depend on fixed geometry, stress and modulus C. This is a displacement-readout theorem, not an error rate for estimating elastic singular amplitude from diffraction.

For the upper bound, use the exact log-annular formula on [r,2r]. Raw displacement error δ gives error O(δ/sqrt r) in each normalized moment and hence in the estimated log-average. The true average differs from J_* by O(r^η). Choose r comparable to δ^(1/(η+1/2)). There is no derivative of the noise, and the log interval has fixed positive length. The continuum formulation assumes an integral observation or a sufficiently calibrated quadrature; few point samples with unknown spatial smoothness are not equivalent.

For the matching lower, use w_R=B_R χ(r/R) sqrt(r) sin θ with a fixed cutoff χ=1 for r≤R/2 and zero beyond r=R, and B_R=c R^η. The stress, curl of the eigen-shear, crack-face traces, and outer displacement remain unchanged. As in the linked result the small-circle J shift is a nonzero multiple of B_R. At radii ≥R/2 the contour differs from its new limit by at most C' B_R (the derivative factor on the transition shell contains r/R≤1), which is ≤C'' r^η. Thus both states obey the same fixed modulus prior if c is small. Their displacement sup separation is O(R^(η+1/2)), while their limit separation is ≍R^η. With R chosen so displacement difference is at most twice the noise, a common midpoint record cannot distinguish them even with the entire displacement field. This lower family allows the near-tip weak-L⁴ compatible ambiguity from the preceding note; a separate prior excluding it would instead make the elastic field sufficient for the limiting conventional value.

Run `python3 check.py | cmp - replay.txt` for the exact trigonometric coefficients and rate balance. No claim is made for mixed in-plane fracture, noisy stress fields, or physically evolving source terms.
