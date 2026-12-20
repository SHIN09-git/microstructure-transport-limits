# Stable separation of three-dimensional interface energy and mobility without differentiating the data

Research draft, author checked; not independently reviewed or experimentally validated.

The [curvature-probe uniqueness result](https://github.com/SHIN09-git/microstructure-transport-limits/tree/ba30c7dd403bb4f96492e6aa049a504fdbd57c8d/grain-three-dimensional-curvature-probes) identifies both energy and mobility from the resolved tensor B=M(Hess γ+γI) up to a scale and an odd linear gauge. Although the exact constructive formula differentiates B, the inverse is in fact pairwise Lipschitz in a plain L² error norm under a uniform Lipschitz stiffness and positive mobility prior. Finite angular sampling also has a sharp worst-case rate for this model. Those are information conclusions, not practical curvature extraction from a moving microscopic interface.

## Pairwise stability

On S² suppose γ_i is even, has mean 1, with A_i=Hess γ_i+γ_i I uniformly positive definite and bounded in W¹,∞. Let M_i be measurable with positive uniform lower and upper bounds. Put B_i=M_i A_i. Then
```
||γ₂−γ₁||_(H²) + ||M₂−M₁||₂ ≤ C ||B₂−B₁||₂.
```
Constants depend on fixed priori constitutive bounds, not derivatives of M or of B. A pure scale perturbation has been excluded by the mean normalization; evenness excludes all odd linear functions. A small constant perturbation of M in the interior of its bounds shows that no higher exponent in uniform L² data noise can replace the linear one. The forward direction is bounded in the same norms because A and M have fixed upper bounds, so this also gives equivalence of the two metrics on the class.

**Proof.** Define c=M₁/M₂ and E=(B₂−B₁)/M₂. Then A₂=c A₁+E. Both A_i are Codazzi, so distributionally
```
(∇_i c) (A₁)_jk − (∇_j c) (A₁)_ik
 = −(∇_i E_jk−∇_j E_ik).
```
In each smooth local orthonormal frame choose i=1,j=2, k=1,2. The pointwise 2×2 map on grad c has determinant det A₁ up to sign, so its inverse is uniformly W¹,∞ on these frames. With a finite partition of unity, multiplication by these coefficients is bounded on H⁻¹ by duality with H¹. Thus ||grad c||_(H⁻¹)≤C||E||₂. No derivative of M₂ is used: E is merely L² and only its distributional derivative is used inside H⁻¹. The Codazzi product rule holds with c∈L∞ and A₁ W¹,∞. To obtain ||c−mean(c)||₂≤C||grad c||_(H⁻¹), solve −Δu=c−mean(c) and test by grad u; the H² Poisson bound gives ||grad u||_(H¹)≤C||c−mean(c)||₂. Now A₂−mean(c)A₁ has L² norm O(||B₂−B₁||₂). Take trace and invert (Δ+2) on even functions; the spherical-harmonic eigenvalues 2−l(l+1) do not vanish for even l and give an L² to H² bound. The mean normalization of γ gives |1−mean(c)| of the same order. Finally M₁−M₂=(c−1)M₂. This proves pairwise stability without estimating a numerical curl of measured B.

## Finite directional readouts

Assume in addition M Lipschitz with a uniform bound, so B is Lipschitz under spherical parallel transport; this is distinct from the full-field theorem. Let N be the total number of scalar curvature-speed readings; at each requested normal one may choose a second fundamental form of norm at most 1, and read tr(BL) with deterministic absolute noise ε. The H² plus L² uncertainty above has worst-case order
```
max{ε, N^(-1/2)}
```
for small noise and large N, with fixed nontrivial interior parameter margins. Here a single local reading does not reveal a neighborhood or an entire evolving surface; the finite-budget claim uses that oracle exactly.

For the upper bound, take a spherical net of O(N) points with cover radius O(N^(-1/2)), using at most floor(N/3) normals, and at each read three well-conditioned rank-one curvature projections in its tangent plane (two orthogonal and their bisector). Difference between any two admissible B conforming to the readings is O(ε) at sampled normals and O(ε+N^(-1/2)) at other points by Lipschitz parallel transport. Apply the pairwise theorem. Either an exact feasible set selection or diameter estimate suffices; optimization complexity is not claimed.

For the finite-read lower bound, build >2N disjoint antipodal pairs of spherical caps with radius h=c N^(-1/2), possible by standard sphere packing on a fixed interior patch of one hemisphere and its opposite. Run any deterministic adaptive protocol on the isotropic baseline. At least N cap pairs were not touched by any queried normal. On both caps of each untouched pair add identical antipodally even transported smooth energy bumps of size h³, each with zero integral and nonzero rescaled Hessian. For example take h⁵ times the spherical Laplacian of a smooth cutoff scaled in normal coordinates, and use its antipodal image; compact support gives zero integral and normal-coordinate scaling gives A perturbation size O(h), W¹,∞ bounded, and squared H² norm bounded below by c h⁴ per cap. A fixed sufficiently small amplitude preserves all positive margins and the energy mean. Keep M unchanged. The changed B is exactly zero at every recorded normal, irrespective of the chosen L; hence the full noiseless adaptive path is unchanged. The disjoint omitted caps give H² separation at least c sqrt(N)h²≈c N^(-1/2). The independent ε lower bound follows by changing constant M slightly while retaining uniform curvature bound, so any angle and projection record can be made identical within ε. No worst-input randomized-budget theorem is claimed here.

Run `python3 check.py | cmp - replay.txt` for the exact Codazzi determinant and finite-sampling exponent arithmetic. The determinant check is not the negative-norm proof, and supported perturbations are continuum energies, not manufactured materials. Unknown body forces, faceting, curvature-estimation error and thermal history remain outside scope.
