# Five axial views are necessary and sufficient for uniform equilibrium-stress reconstruction

Author-checked research draft; no independent review or experiment.

[Lionheart and Withers, Theorem 7.1 and following paragraph](https://iopscience.iop.org/article/10.1088/0266-5611/31/4/045005) gave six-axis sufficiency for unrestricted strain and specifically asked about using fewer rotation axes or more of each diffraction pattern. [Uzun and Korsunsky, Eigenstrain tomography](https://www.sciencedirect.com/science/article/pii/S1359645425011590) use a single axial component and a finite eigenstrain basis to obtain mechanically admissible stress reconstructions. We address the exact equilibrium-constrained intermediate question: how many full axial scalar channels are needed for a *uniform* inverse without a finite eigenstrain basis? No claim is made that an experimental reconstruction using additional modeling priors is wrong.

## Data and stress class

An axial view about unit v yields the scalar field y_v(x)=vᵀε_e(x)v after full slice-by-slice scalar Radon inversion in planes perpendicular to v. This is the axial component only, not a projection of the full transverse tensor; no partial-view loss, discretization, peak-fitting error or imaging body-force artifact is silently absorbed. Error is measured in the product L² norm of these scalar fields (equivalently a scalar Radon data norm with the usual Fourier-slice half-derivative in detector offset under full coverage). Equilibrated stress σ is symmetric, compactly supported or supported in a bounded traction-free body and extended by zero, with div σ=0 in distributions. Known elasticity C maps symmetric ε_e to σ and is uniformly positive definite. A smooth stress constructed below, supported strictly inside the material, is admissible for unconstrained eigenstrain: take total displacement zero and eigenstrain −C⁻¹σ. Thus imposing compatibility of total strain alone does not remove the examples.

**Result.** For homogeneous known C, five suitably chosen fixed axial views uniformly and stably reconstruct all such σ, and no four fixed axial views do so. With known isotropic elastic moduli that vary in space subject to positive finite bounds, the same explicit five views suffice and no four suffice if C is continuous in some interior neighborhood. For a smoothly heterogeneous anisotropic elasticity, a sufficient five-view design is given below by a uniform nonsingularity condition; we do not assert that condition for every heterogeneous texture. These are stability counts; generic exact uniqueness can require fewer views.

## Why four cannot be uniformly stable

The map from a constant stress matrix S to the m axial components of C⁻¹S has a kernel of real dimension at least 6−m≥2. Its determinant, restricted to any two-dimensional kernel subspace, is an odd continuous cubic. On that subspace's unit circle it has opposite values at antipodes or is already zero. Thus it has a nonzero singular symmetric S, including when every matrix in that plane is singular. Choose a unit ξ with Sξ=0. If Q=[ξ]_× is the cross-product matrix, there is a symmetric constant P with Q P Qᵀ=S, because the cross-product map restricts to an invertible rotation on ξ⊥ and S acts there. Let D_× denote the matrix cross-product differential operator with symbol i[ξ]_×, and form the real equilibrium field
```
σ_N = −N⁻² D_× [ ψ(x) cos(N ξ·x) P ] D_×^T
```
where the right differential operator denotes a derivative on the other tensor index, so the second-order symbol gives +Q P Qᵀ after the displayed minus sign. In coordinates the unscaled double curl is ε_(i k l) ε_(j m n) ∂_k∂_m F_(l n). It is symmetric and exactly divergence-free by commutation of mixed derivatives; all support stays in the compact bump ψ. Its leading term is ψ cos(N ξ·x) S and the error is O(1/N) in L². Since S is in the measurement kernel, all measured scalar norms are O(1/N), while its stress norm tends to a strictly positive constant (averaging cos² on compact support). Thus no geometry-independent positive constant bounds stress by the m≤4 resolved axial fields, even inside a body with compatible total strain and zero exterior traction.

For known C(x) continuous near one interior point x₀ the same argument freezes its value there. Localize ψ to radius N^(-1/2), normalizing its L² norm. The second-order field still has O(N^(-1/2)) relative derivative error, and the leading axial kernel leak tends to zero by continuity. The change in normalization does not affect the nonzero limiting stress norm since the rescaled support contains a growing number of oscillations. This proves the negative count also in that heterogeneous case.

## Explicit five-axis design and inversion

Take five equally spaced azimuths about a cone
```
v_j = (sqrt(2/3) cos(2πj/5), sqrt(2/3) sin(2πj/5), 1/sqrt(3)),  j=0..4.
```
For a symmetric ε, its axial quadratic restricted to the cone is a linear combination of 1, cosθ, sinθ, cos2θ, sin2θ. Five samples recover these coefficients by discrete orthogonality, leaving exactly the one-dimensional nullspace ε*=diag(1,1,−2). Let ε₀(x) be the pointwise minimum-Frobenius-norm matrix recovered from the five readouts, so ε_e=ε₀+λ ε*. Its L² norm is bounded by (3/sqrt5) times the joint L² readout norm: the squared singular values on ε*⊥ are 5/3, 10/9 twice and 5/9 twice. These follow by the orthonormal matrix basis I/sqrt3, the symmetric xz/yz off-diagonals divided by sqrt2, diag(1,−1,0)/sqrt2 and the symmetric xy off-diagonal divided by sqrt2.

For isotropic C(x), even if its Lamé parameters vary, C(x) ε*=2μ(x) ε* because tr ε*=0. Equilibrium gives
```
ε* ∇(2μ λ) = −div(C ε₀).
```
Here ε* is an invertible constant matrix; μ may be merely bounded above and uniformly away from zero. Extending everything multiplied by the strain or stress by zero, the equation holds in distributions on ℝ³ for the traction-free class, or directly for compact support. Fourier transform gives a stable scalar recovery of 2μλ: for ξ≠0 project the data divergence onto iε*ξ, whose norm is ≥|ξ|. Dividing yields ||2μλ||₂≤||C ε₀||₂ (Frobenius norm). This likewise bounds σ since its extra term is (2μλ)ε*. No spatial derivatives of μ occur in the bound. The formula distinguishes exactly which part is measured and which is inferred through equilibrium.

For homogeneous general C, choose an indefinite symmetric E* with C E* nonsingular. Such E* exists because the indefinite strains are open and det(C E) is a nonzero polynomial when C is invertible (e.g. it is nonzero at C⁻¹I). Up to sign and rotation, E*=diag(a,b,−c) with a,b,c>0 can be chosen nonsingular. Sample its null cone at five equally spaced azimuths using normalized (sqrt(c/a) cosθ, sqrt(c/b) sinθ,1). Before dividing by length squared, the same five trigonometric terms show the axial nullspace is exactly the span of E*. Again ε_e=ε₀+λ E*, and equilibrium gives (C E*)∇λ=−div(C ε₀). The smallest singular value of C E* and that of the axial design on E*⊥ give an explicit finite bound by the same Fourier solution. This proves sufficiency for every constant SPD tensor, without requiring isotropy.

For smooth heterogeneous anisotropic C a similar stability conclusion holds on a fixed bounded body if one can choose an indefinite nonsingular constant E* for which A(x)=C(x)E* is uniformly invertible on a neighborhood of the support and A is W²,∞ there. From ∇λ=A⁻¹ [div(λ A)−λ div A], multiplication on H⁻¹ and compact cutoffs give
```
||λ||₂ ≤ C ( ||div(λ A)||_(H^−1) + ||λ||_(H^−1) ).
```
Here all norms are on ℝ³ with support fixed; the identity follows from the weak product rule, and H⁻¹ multiplication follows by duality from W¹,∞ on H¹ (extend coefficient multipliers with a cutoff equal to one near support). On the kernel ∇λ=−(A⁻¹ div A)λ, so λ∈H¹; along almost every coordinate line it solves a first-order bounded-coefficient equation with zero outside the support, hence vanishes. A compactness contradiction, using the compact embedding of fixed-support L² into H⁻¹, absorbs the latter term. Thus an equilibrium solution's missing λ is stably determined. The uniform nonsingularity assumption is additional; no existence of a common design is proved for arbitrary anisotropic textures.

## Why exact uniqueness is a different number

In homogeneous isotropic elasticity the three orthogonal axial views recover the three diagonal stresses, since diagonal compliance is an invertible map at positive bulk/shear moduli. On every Fourier frequency with ξ₁ξ₂ξ₃≠0, the three equilibrium equations then determine the three off-diagonal stresses, by a linear system of determinant −2ξ₁ξ₂ξ₃ up to row/column ordering. This yields exact L² uniqueness without a basis but can be arbitrarily ill-conditioned near the exceptional planes, consistent with the lower bound above.

The single-axis input in Uzun and Korsunsky is used with a finite spatial basis. Equilibrated compactly supported invisible smooth examples can also be built *exactly* for m≤2 constant measurement functionals: take three Fourier-polynomial double-curl tensors from constant potentials that span Sym(ξ⊥) at some ξ. Solve the m homogeneous polynomial equations in three coefficient polynomials by a nonzero rational null vector and clear denominators. These three symbols are independent on an open frequency set, so the resulting polynomial tensor is not identically zero; choose real differential operators (the double-curl symbols are homogeneous quadratic, and one can choose same-degree polynomial minors with a consistent parity). Apply to a compact smooth scalar bump with nonzero Fourier transform on some of that set to produce a real, nonzero, symmetric, exactly equilibrated invisible stress. Neither exact nor approximate ambiguity here requires an incompatible total strain. More directional observables or experimentally justified restrictions can remove it.

Run `python3 check.py | cmp - replay.txt`. Checks validate cone conditioning and a double-curl symbol; the proof is analytically global, not a voxel inversion or a statement of instrument error. No claim of priority or journal tier is made.
