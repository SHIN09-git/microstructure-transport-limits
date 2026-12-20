# Nonlinear diffusion separates an exactly linearly aliased electrode geometry

Author self-check, ideal bounded diffusion; no experiment, external review or priority claim. Concentration-dependent diffusivity already contributes to second-harmonic electrochemistry, see [Kirk et al., 2023](https://arxiv.org/abs/2209.03961), and model selection with second harmonics is an active topic, e.g. [bounded-diffusion transmission models](https://doi.org/10.1149/1945-7111/ae4897). The specific theoretical test here is a pair with **identical full linear data**, and a complete ideal identification from both linear and weak second-harmonic data.

Use the [parallel geometry family and zero-kinetics baseline](../bounded-diffusion-geometry-equivalence/README.md), allowing slab, sphere and radially fed cylinder, known common D0=c²>0, fixed finite positive diffusion-length windows, and the same diffusivity law D(C_base+u)=D0+D1 u+O(u²) in all particles. Assume common prescribed concentration at the active boundary, not current control, no extra interface dynamics or capacitive terms. A common unknown quadratic static conversion of the input to boundary concentration is allowed below. Neither device noise nor higher-amplitude dynamics is modeled.

## Exact second-harmonic transfer coefficient

Drive the first-order complex boundary component h exp(st), and write the second-order exp(2st) coefficient per h² as V, with zero second-order prescribed concentration initially. For a real sinusoid the usual factors depend on amplitude convention; all formulas here use this complex coefficient convention. Let U_s solve (s−D0Δ)U_s=0 with boundary value 1 on the active surface and no flux on the others. With volume integrals over all independent channels, put Q(s)=D0∫_active ∂_n U_s (positive inward uptake under boundary concentration increase, n outward). Direct differentiation of u_t=div(D(u) grad u) gives

    (2s−D0Δ)V = (D1/2) Δ(U_s²).
    W = V + (D1/(2D0)) U_s²,
    (2s−D0Δ)W = (D1 s/D0) U_s²,

with W boundary value D1/(2D0) on active surface and zero outward derivative on all impermeable surfaces. The second harmonic of inward uptake is D0∫_active ∂_n W. Apply Green's identity against U_(2s) to get the exact coefficient

    Q2(s) = (D1/(2D0)) Q(2s) − (D1 s/D0) ∫ U_(2s) U_s².

For definiteness the proof works on positive real Laplace s, with analytic extension to physical imaginary frequencies and use of the second-harmonic coefficient. The kernels in these coefficient equations are the regular bounded diffusion solutions; no high-frequency continuation algorithm is asserted. A common boundary input conversion u_boundary=h exp(st)+κ h² exp(2st)+… adds just κ Q(2s), so the contrast for linearly equal specimens is unchanged.

## Prove a signed fourth-order-in-frequency split of the exact alias

Write U_s=1+s w+s²v+s³z+…, where w=(D0Δ)^(-1)1, v=(D0Δ)^(-1)w, z=(D0Δ)^(-1)v in the mixed homogeneous boundary space. The inverse is negative and self-adjoint. Since Q(s)=s∫U_s, identical Q fixes active volume and integrals of w,v,z. Also ∫w²=∫v and ∫wv=∫z by self-adjointness. The expansion of U_(2s)U_s² through s³ has the coefficients

    1 ; 4w ; 6v+5w² ; 10z+14wv+2w³.

Thus for two linearly joined models the first possibly distinct term in Q2 is −2(D1/D0) s⁴ Δ∫w³, with remainder O(s⁵). For spherical radius R, w=(r²−R²)/(6D0); for slab half-thickness R, w=(z²−R²)/(2D0). Per active area, the cube integrals are −2R⁷/(8505 D0³) for the sphere and −2R⁷/(35 D0³) for the slab. For equal active area A0 on the small spheres and slab versus twice A0 on the spheres of radius 2R, with Δ=mixed minus large, the difference in cube integrals is 8 A0 R⁷/(2835 D0³). Therefore

    Q2_mixed(s) − Q2_large(s) = −16 D1 A0 R⁷ s⁴/(2835 D0⁴) + O(s⁵).

D1≠0 breaks exact degeneracy, even though ordinary linear EIS cannot distinguish the pair at any frequency. The separation is order h² in input amplitude and fourth order in low frequency; it may be hard to measure.

## Full exact linear + nonlinear identification in the ideal family

Q already identifies cylinder area and signed sphere-effective measure. With c fixed and a common D1≠0, Q2 divided by (D1/D0)c x, x=sqrt(s), is an integral in area of normalized real kernels q_j(t), t=τx. This scaling follows from the formula above: Q(2s) per area is c sqrt(2) x F_j(sqrt(2)t), and the second term after normalization is t ∫_0^1 U_(2s)(u) U_s(u)² u^(j−1)du in the dimensionless radial/planar coordinate u. Subtract the cylinder contribution from Q2 and the contribution of the effective sphere area. What remains is ∫Ψ(τx)dm_slab with

    Ψ(t)=q_slab(t)+q_sphere(t)−2 q_sphere(2t).

By the computed alias split, Ψ(t)=−(16/2835)t⁷+O(t⁹) as t↓0. At real t→∞ each q_j=O(1+t) since F_j bounded outside a neighborhood of zero and 0≤U_s≤1 by the maximum principle. Therefore the Mellin integral of Ψ is holomorphic on −7<Re p<−1, and not identically zero (Fourier uniqueness on log t with any fixed real weight in the strip). Two candidate slab measures with identical residual give MΨ(p) ∫τ^(−p)dΔm_slab=0 by Fubini, justified by compact τ support away from zero and the two kernel bounds. On some nonempty real interval the Mellin transform is nonzero. The compact-support moment transform is entire in p, hence vanishes identically and the signed difference measure is zero. Sphere area follows by reversing the effective-measure identity. Thus the ideal weak nonlinear functions distinguish all three distributions, not just the witness.

If D1 and common boundary quadratic coefficient κ are initially unknown, both are in principle accessible. The leading second-harmonic term is 2κ s V_total. Subtract κ Q(2s), known from the baseline, then the coefficient of s² is −2(D1/D0)∫w, with ∫w<0 for any nonempty ideal geometry and already known from Q. If D1=0, only the common boundary term remains at this order and the original linear geometry ambiguity is not removed. If D1 differs by particle, this proof does not establish uniqueness. Neither the small-s coefficients nor Mellin inversion are presented as stable estimators.

Run `python3 check.py | cmp - replay.txt`. Polynomial inverse-Laplacian checks over rational radii verify equality of lower orders and the exact separating coefficient.
