# Identical coarse phase images can hide simultaneous elastic stiffening and softening

Research stage, author self-check. For two fixed mechanically stable **isotropic** Lamé phases with distinct shear moduli, take a flat registered stack and corrugate one interface in a fixed horizontal direction. The entire leading stiffness variation on the six-dimensional symmetric strain space has inertia
```
(positive, negative, zero) = (3,2,1).
```
In particular compare same-amplitude corrugations of frequencies m and 2m, with amplitude κm⁻ᵝ in the smooth-class examples. Their coarse/band-limited phase images agree as in the [elastic imaging theorem](../ct-stacked-linear-elasticity-identifiability/README.md), yet the higher-frequency sample has larger energy on a three-dimensional load subspace and smaller energy on a two-dimensional subspace, each with size of order m^{1−2β} on fixed nonzero loads away from the null. The null eigenstrain remains exactly null in the *difference* of the two effective stiffness tensors, not in either stiffness itself. A scalar claim of universal stiffening or softening would therefore be wrong even in this specific simple registered geometry. This is not a claim about arbitrary anisotropic phase tensors, finite strain, or a manufactured interface.

## 1. The quadratic symbol as a boundary trace calculation

Take the moving plane z=t, q along horizontal x (positive frequency), and y transverse. Choose a symmetric macroscopic strain E, and let M_A,M_B be the two constant flat total displacement gradients immediately below and above the active plane (the phase order can be arranged this way). Write r_j=M_j e_z and σ_j=C_j sym M_j, with common traction σ_j e_z, and common tangential displacement gradient. A reference flattening maps z to z+w with w=gχ supported in a strip of width O(1/|q|), g=ε cos(qx), χ=1 at the plane. For any full gradient M the exact transformed energy of a phase is
```
(1+w_z) W(M) − 2 σ(M):(M e_z ⊗ ∇w)
       + W(M e_z ⊗ ∇w)/(1+w_z),
W(M)=sym M : C : sym M.
```
This follows from the same rank-one inverse and determinant as in [the conductivity calculation](../ct-stacked-anisotropic-phase-identifiability/README.md), but uses the vector displacement pullback and symmetric elastic strain. At the flat optimum the first variation integrates to zero since g has zero horizontal mean. In the second variation, complete the square in each phase with residual displacement v_j^*=v−r_jw. Its trace difference at the active surface is (r_B−r_A)g, with no jump elsewhere. The remaining linear term is −2 integral [σ] ∇_tan g ·v_trace. To see this, integrate the row-divergence-free vector-flux tensor w_z σ−(σ∇w)⊗e_z in both phases. The tangential phase-matrix stress jump drives the surface term. Replacing v_trace by either residual trace does not change it because the extra integral is a constant times integral g∇g=0. Conversely the residual traces with this jump reconstitute continuous physical displacement.

Let d=r_B−r_A and f=i(σ_A−σ_B)e_x. At the +q mode with g Fourier coefficient ε/2 real, the half-space energy minimization, in units |q|ε²/4, is
```
min_{X−Y=d} [ X* Z_A X + Y* Z_B Y − 2 Re(X* f) ].
```
Z_A and Z_B are the normalized elastic Dirichlet-to-Neumann matrices for the lower and upper half-spaces. The value is
```
d* Z_B d − (Z_B d + f)* (Z_A+Z_B)⁻¹ (Z_B d + f).
```
The two Fourier signs give total prefactor |q|ε²/2 multiplying this real quadratic symbol. The actual finite-stack symbol tends to the half-space symbol as |q| grows: at fixed active traces, release the ends of subslabs extending to halfway to the next interfaces for a lower bound and impose zero there for an upper bound. After rescaling z by |q| these local slabs grow to half-spaces. The zero-end upper bounds tend to the half-space energies by cutting off their decaying minimizers. The free-end lower bounds increase to the same values: bounded energy gives weak compactness on every fixed subslab by Korn at nonzero horizontal frequency, and the limit is an admissible finite-energy half-space field with the prescribed trace. Uniformity for bounded vectors follows since the energies are quadratic forms on a finite-dimensional trace space. Thus the symbol convergence does not assume exact decoupling at finite wavelengths.

As [in the structural image bound](../ct-stacked-linear-elasticity-identifiability/README.md), the common null Lagrangian supplies full-gradient coercivity for the pulled-back form; its geometry-independent value does not affect the variation. The deformation derivative is O(|q ε|) on volume O(1/|q|). The first forcing in gradient energy norm is O(√|q| |ε|); the higher-order forcing is O(|q|^{3/2} ε²); the direct cubic Taylor remainder is O(|q|² |ε|³). The variational correction therefore yields an error O(|q|² |ε|³) in the second-order stiffness expansion, besides the o(|q|ε²) from finite-slab symbol convergence. For |q ε|→0 these are smaller than the leading term uniformly on bounded E.

## 2. Explicit isotropic half-space matrices and inertia

In the y anti-plane component the normalized impedance is μ. In the x,z sagittal coordinates define
```
u_j=2 μ_j (λ_j+2μ_j)/(λ_j+3μ_j),
v_j=2 μ_j²/(λ_j+3μ_j),       u_j>v_j>0.
```
The upper half-space matrix on (x,z) is [[u,-i v],[i v,u]], the lower its complex conjugate. For a short derivation scale |q| to one and solve the two decaying Lamé ODEs at z>0 with boundary trace a. The displacement is (a+z b)e^{-z}, with b_x=−d₀(a_x+i a_z), b_z=i b_x, d₀=(λ+μ)/(λ+3μ); substitution into the static Lamé equations proves these relations. Evaluate the outward traction σ(−e_z) at zero to obtain the displayed matrix. Reflect z for the lower half-space. Perfect phase bounding in the bulk is assumed.

Separate the six strain coordinates as follows.

* **Anti-plane sector E_xy and E_yz.** The normalized symbol is (μ_A μ_B d_y²−F_y²)/(μ_A+μ_B), where F_y=(σ_A−σ_B)_yx=2(μ_A−μ_B)E_xy, and d_y is a nonzero multiple of E_yz when the shear moduli differ. These are independent loads, so this sector contributes one positive and one negative direction.
* **Sagittal shear E_xz and the three diagonal strains.** Put S=u_A+u_B, Δv=v_A−v_B, D=S²−Δv²,
```
P=[u_B(u_A²−v_A²)+u_A(u_B²−v_B²)]/D > 0,
J=(u_A v_B+u_B v_A)/D,
T=S/D > 0.
```
The symbol on this sector, from the 2×2 inverse above, is
```
P(d_x²+d_z²) + 2J F_x d_z − T F_x²,
       F_x=(σ_A−σ_B)_xx .
```
Common flat shear traction makes d_x a nonzero multiple of E_xz when μ_A≠μ_B; it does not appear in the normal-strain expressions d_z,F_x. This gives a second positive direction. On the diagonal-strain subspace d_z,F_x are independent linear forms: the choice (E_xx,E_yy,E_zz)=(1,−1,0) has d_z=0 and F_x=2(μ_A−μ_B)≠0. The form d_z itself cannot vanish identically unless λ_A+2μ_A and λ_B+2μ_B agree and λ_A/(λ_A+2μ_A)=λ_B/(λ_B+2μ_B), which would make the two phases equal. These conditions follow directly from the common normal traction (λ_j+2μ_j)r_{j,z}+λ_j(E_xx+E_yy) and the prescribed layer average of r_z. Thus the diagonal sector's rank-two block has determinant −PT−J²<0 and contributes one positive, one negative, and one zero direction.

No scalar reciprocal-conductivity identity has been used. The combined inertia is (3,2,1) exactly at the symbol level. For the actual two materials choose g_m=ε_m cos(2πm x) and h_m=ε_m cos(4πm x), ε_m=κm⁻ᵝ. Their stiffness difference, faster minus slower, has the same five nonzero signs for large m by the controlled expansion. The sixth is exactly zero: take the diagonal strain
```
E_xx=E_zz=c,   (λ_A−λ_B)(2c+E_yy)+2(μ_A−μ_B)c=0.
```
This is a one-dimensional nonzero space when μ_A≠μ_B (if λ_A=λ_B, use c=0). The two affine stresses then agree in the x- and z-traction columns; all actual interface normals of these specimens lie in that plane. The same affine field is the true solution for that load in both materials, with identical average stress by equal phase fractions. Hence the full stiffness-difference operator annihilates this strain exactly, not merely its quadratic evaluation on it. Positive and negative subspaces refer to the difference, while each physical effective tensor remains coercive.

If μ_A=μ_B, [Hill's exact law](https://doi.org/10.1016/0022-5096(63)90036-X) makes all stiffness differences vanish at fixed volume. The equal-shear cancellation is also an exact check of the above symbol and its signs. The particular zero strain above is tied to a fixed extrusion direction; no universal invisible load is claimed for interfaces depending on both horizontal coordinates.

## Replay

`python3 check.py | cmp - replay.txt` after `sha256sum -c SHA256SUMS` verifies exact rational signs, load independence, the affine null load, and equal-shear cancellation for finite illustrative parameter choices. The PDE expansion and inertia arguments are analytic, not an experimental test or a claim to priority.
