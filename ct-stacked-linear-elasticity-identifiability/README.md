# Resolution limits for stacked elastic composites, and the exact equal-shear exception

Research stage, author self-check; linear elastic continuum model, not a mechanical test or a manufacturing specification. In the [registered separated stack](../ct-blurred-stacked-layer-minimax/README.md) take two fixed, perfectly bonded isotropic phases of Lamé parameters (λ_A, μ_A) and (λ_B, μ_B), with positive shear and bulk moduli. The target is the full periodic effective stiffness. For uniform C^β graph priors with noninteger β>1, if μ_A≠μ_B the worst stiffness ambiguity from the exact phase image band through horizontal Q and vertical indices 0…p is Θ(Q^{−(2β−1)}), and with a fixed Gaussian PSF and adversarial L² error δ it is Θ((log(1/δ))^{−(β−1/2)}). The uniform C¹,¹ endpoint has the sharp Q⁻³ and log⁻³/² rates as in the scalar case. The matching lower examples allow small graph perturbations of a flat stack. If the shear moduli instead agree exactly, **geometry creates no stiffness ambiguity once phase volumes are known**: this is Hill's classical exact relation, not a new result. It explains why merely differing bulk moduli do not imply the imaging lower bound.

The upper estimates apply more generally to any fixed two uniformly positive elastic tensors on symmetric strains. We do not claim the anisotropic elastic lower bound or classify all anisotropic exact relations. Scalar SPD conductivity and fourth-order elasticity are different models.

## 1. Coercivity and regularity without confusing the two models

For symmetric macroscopic strain E, let displacement be u(z)=E z+v(z) with periodic v. Write M=Du, S=sym M, and W=S:C_phase:S. Minimize the volume integral of W. A translation of v is irrelevant, and periodic Korn gives well-posedness. For the local transmission regularity used in the proof, add the **same** quadratic null Lagrangian to both phases:
```
N(M) = (tr M)² − tr(M²) = (tr S)² − |S|² + |skew M|².
```
For any affine-periodic displacement its integral is N(E): the linear terms average to zero and integration by parts shows integral (div v)² = integral tr((Dv)²). Thus W+cN has the same minimizers and changes the effective quadratic energy by only cN(E), independent of geometry. Choose a fixed c>0 smaller than the two elastic ellipticity constants on symmetric matrices. Then W+cN is uniformly positive on **all** matrices, since it is bounded below by (ellipticity−c)|S|²+c|skew M|². The strongly elliptic **system** now satisfies the hypotheses of the [piecewise Schauder transmission estimate](https://arxiv.org/pdf/2008.06797#page=4) with uniform chart constants. The affine-periodic physical elasticity problem is weakly equivalent: the added first variation vanishes distributionally because its coefficient is common to the two phases. The same device provides full-gradient coercivity in pullback energy comparisons. This is not an assumption that the unaugmented elastic quadratic form itself controls skew gradients.

## 2. Registered image upper theorem

The graph data inversion and frequency estimates are independent of the constitutive law. Under the localized vertical comparison Φ=I+V, displacement is composed with Φ, remaining in the same affine-periodic load class; its gradient becomes M(DΦ)⁻¹ in the transformed energy and the Jacobian factor is det DΦ. For physical stress σ=C S, the derivative of the unaugmented energy with respect to V is
```
integral [W I−2 Mᵀσ] : D V .
```
This stress-energy matrix is divergence-free inside each homogeneous phase: symmetry of σ, the identity ∂_j M_ik=∂_k M_ij, and div σ=0 cancel the derivatives of W against those of Mᵀσ. Displacement is continuous, its tangential derivative is continuous, and the physical traction σn is continuous across a bonded interface. Consequently tangential components of the stress-energy jump against n vanish; the remaining scalar density is the jump in W−2(∂_n u)·(σn) in consistently oriented normal coordinates. At the upper/lower graph, n_z dS gives ± the horizontal volume element. These quadratic trace densities are uniformly C^{β−1} by the augmented transmission estimate.

For the small comparison strip of thickness 1/Q, the linearized form error is O(Q^{1−β}) and its higher order correction contributes O(Q^{−(2β−1)}): expand the exact pulled-back matrix with uniformly positive augmented-energy coercivity, and bound the optimizing corrector change in energy by the coefficient perturbation applied to the bounded base gradient. The added null-Lagrangian difference between geometries is zero. The first variation pairs the displacement of the interfaces with their stress densities; the same low-pass argument in the [two-moving-graph theorem](../ct-blurred-two-moving-layer-minimax/README.md) brings factors Q⁻ᵝ and Q^{−(β−1)}. This gives the stated upper rate uniformly on unit symmetric E, hence in the norm of the effective stiffness on symmetric strains. Gaussian noise uses the same horizontal mode threshold Q∼√log(1/δ) via the measured vertical moments.

At C¹,¹ the augmented matrix is piecewise Lipschitz in a flattened chart. The [frozen-problem endpoint proof](../ct-stacked-c11-endpoint-imaging/README.md) uses only homogeneous strongly elliptic transmission estimates in the two frozen phases, also valid for systems. The energy, derivative and non-endpoint Schauder estimates used in that proof are available for the augmented elasticity system. It gives Zygmund gradient traces, hence Zygmund stress densities and exact O(Q⁻¹) high-pass stress error. Pairing this with the O(Q⁻²) unresolved height yields Q⁻³. This does not assert a globally Lipschitz stress trace.

## 3. Sharpness when isotropic shear moduli differ

Choose a graph pair that varies in a single horizontal direction y and is extruded along x, with the same flat-stack geometry and equal amplitude cosine waves of frequencies m and 2m as in the [scalar construction](../ct-blurred-stacked-layer-minimax/README.md). The microgeometry and full phase images have the same comparisons. Drive engineering shear with affine displacement u₁=y (the macroscopic gradient differs from pure symmetric shear only by an affine skew matrix, which does not change elastic energy). By averaging correctors in the invariant x direction, convexity shows the minimum can be taken x-independent. The out-of-plane displacement v₁ contributes the anti-plane energy μ_phase |e_y+∇_{y,z} v₁|²: its strain is shear with zero trace. The remaining displacement components give an independent nonnegative in-plane energy at zero in-plane loading and can vanish. Hence this particular effective elastic shear energy is exactly the scalar periodic conductance with phase coefficients μ_A, μ_B. For distinct μ these have the strictly nonzero rate lower bound from the same-view sinusoidal pair. The operator-norm lower bound for the full elastic response follows from that fixed shear load. At least one target response differs, not every modulus.

Likewise, for isotropic phases with distinct μ, the previous [local bit readout derivation](../ct-stacked-log-free-phase-bits/README.md) carries over at β≥2: apply the elastic first shape correction to the finite loads that polarize the symmetric-strain stiffness (21 load energies in three dimensions instead of six). For the matching adaptive lower at exact volume, choose the anti-plane shear load at a small corrugated base to ensure nonconstant stress density, as in the scalar shape prior; volume-balanced signed bumps may now be genuinely 3D because the general elasticity shape bound supplies their remainder. This is a mathematical oracle-rate extension, not an elastic measurement protocol at finite strain.

## 4. Equal shear: Hill exact known-volume law

Suppose μ is common while λ(x) may vary by arbitrary geometry. Put t=tr E and
```
L_eff = [average (λ(x)+2μ)⁻¹]⁻¹,        d(x)=L_eff t/(λ(x)+2μ).
```
The function d has mean t. On the torus solve Δφ=d−t with mean-zero φ. Then u=E x+∇φ is a valid displacement with divergence d. Its stress divergence in distributions is
```
2μ ∇Δφ + ∇(λ d) = ∇[(λ+2μ)d−2μt]=0.
```
This identifies the minimizing corrector, and its average stress is exactly
```
average σ = 2μ E + (L_eff−2μ) t I.
```
Thus the effective shear is μ and the effective bulk is L_eff−4μ/3. For a mixture that L_eff depends only on the known phase fractions. This is [Hill's 1963 exact equal-rigidity result](https://doi.org/10.1016/0022-5096(63)90036-X), supplied here in a short periodic proof. Because the normalized imaging PSF preserves global phase fraction, exact DC data alone identify the stiffness in this exception. With unknown volume and adversarial Gaussian image noise the stiffness ambiguity is O(δ), not a logarithmic power; if the two bulk moduli differ, two flat stacks differing in phase fraction cδ have stiffness difference of order δ and Gaussian image distance O(δ) by the L² bound on convolution of an L¹ perturbation. With exact known volume the image/phase-query cost for the entire stiffness is zero in the equal-shear case. Near-equality, not exact equality, does not justify using that zero-cost conclusion.

## Replay and scope

`python3 check.py | cmp - replay.txt`, after `sha256sum -c SHA256SUMS`, checks rational null-Lagrangian coercivity algebra, the constant-shear average stress, and anti-plane energy normalization. The main conclusions are continuum analytic statements, not independent review, industrial validation, or a claim to priority on classical elasticity identities. Unknown bonding conditions, nonlinear elasticity, plasticity, damage, soft or incompressible singular contrasts, and shape classes beyond the registered separated stack have not been tested here.
