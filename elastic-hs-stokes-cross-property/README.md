# A direct stiffness–Stokes permeability cross-property bound in periodic porous solids

Research note, author self-check and exact-arithmetic examples; not peer reviewed or a claim of priority or optimality. [Challis, Guest, Grotowski and Roberts (2012)](https://doi.org/10.1016/j.ijsolstr.2012.07.019) used numerical topology optimization to estimate a periodic bulk-modulus/fluid-permeability Pareto boundary. The established [Gibiansky–Torquato (1996) cross-property bounds](https://doi.org/10.1098/rspa.1996.0015) instead involve **scalar conductivity or diffusion**, not the no-slip viscous-flow tensor. We give a direct analytic bound for Stokes using the elastic stress residual, then compare it with an explicit two-step diffusion bridge. Period length must be specified: permeability transforms like length squared, while elastic moduli are scale invariant.

## 1. Setup and statements

Use a unit cubic torus in dimension d≥2. Solid S of fraction s∈(0,1) is a homogeneous isotropic elastic solid with bulk modulus B_s and shear modulus G_s, and the pore fraction is φ=1−s. Define q as the minimum of ∫ σ:C_s⁻¹:σ (compliance normalization without a factor 1/2) at **unit hydrostatic mean stress** I: admissible symmetric periodic stresses σ∈L² have div σ=0, σ=0 a.e. in the pore, and ∫σ=I. If there is no such stress set q=∞ (bounds depending on q are then vacuous). This is the effective hydrostatic compliance, not the reciprocal of stiffness measured under imposed hydrostatic strain unless hydrostatic stress and strain correspond; they do in a cubic elastic composite. Define
```
q_HS = 1/(B_s s) + d φ/[2G_s(d−1)s],      δ=q−q_HS ≥0 .
```
For viscous flow, K is the periodic **geometric** Stokes permeability tensor with viscosity scaled to one, using periodic divergence-free H¹ velocities that vanish in the solid. In a cell of physical side L, read all permeability tensors below as divided by L².

A tensor of elastic stress residuals R defined in §2 gives the direct Loewner bound
```
K ⪯ (d−1)² Σ_(k≠0) R̂(k) R̂(k)* / (4π² |k|²).
```
For real loading directions take the real quadratic form of this Hermitian sum. In particular q=q_HS implies K=0. In d=3 with no symmetry, K⪯ (G_s/π²) δ I. If the **geometry** is invariant under the cubic group of signed coordinate permutations (elastic cubic isotropy alone is not a substitute), K=k I in d=3 and
```
δ ≥ [3π² k/G_s]/[1−6π² (s/φ) k],
equivalently
k ≤ [G_s δ/(3π²)]/[1+2 G_s(s/φ)δ] .
```
In d=2 any finite q forces K=0 in this periodic solid-void setting; this is a topological degeneracy of the two-dimensional hydrostatic stress problem, not a claim that a porous channel cannot carry flow when the corresponding hydrostatic compliance is infinite.

## 2. Fourier decomposition of the hydrostatic stress and the Stokes estimate

For a finite q take its stress minimizer by coercivity on a weakly closed affine set. Write p=tr σ/d, τ=σ−p I, so ∫p=1 and ∫τ=0. If Δw=p−1 with zero mean w, set
```
τ₀=−d/(d−1) [∇²w−(p−1) I/d],
R=τ−τ₀ .
```
Then R has zero mean, is symmetric, traceless, and divergence free. At each k≠0, τ₀ is orthogonal to such transverse traceless matrices and is the minimum-norm deviator with div τ₀=−∇p. The complementary energy identity consequently reads
```
δ = [1/B_s+d/(2G_s(d−1))] ||p−1_S/s||² + ||R||²/(2G_s).
```
This reproduces the familiar hydrostatic Hashin–Shtrikman endpoint rather than claiming that endpoint as new. It also separates the pressure-deviation part of the gap from the tensor residual relevant to flow.

Inside the pore p=τ=0, hence R=d/(d−1)(∇²w+I/d). For any admissible Stokes u, integration by parts and div u=0 give ∫∇²w u=0 (the solid contributes zero automatically), so
```
∫ R u = mean(u)/(d−1).
```
Fourier Cauchy–Schwarz gives the first stated matrix bound using the Stokes flux variational quotient (f·mean u)²/∫|∇u|². In d=2 a nonzero-mode transverse traceless symmetric matrix is zero, proving the 2D conclusion. In d=3 such a matrix acts as a traceless symmetric 2×2 matrix on k-perpendicular. For a real e, even complex Fourier coefficients satisfy |R̂ e|² = ||R̂||_F² |P_(k⊥)e|²/2: the complex off-diagonal cross terms cancel upon taking the real quadratic form. The universal minimum Fourier frequency square is 4π². Combining this with ||R||²≤2G_s δ proves the general three-dimensional bound.

Under true cubic geometric symmetry the unique minimizing stress transforms covariantly, as does R. Its coefficients on coordinate-axis wavevectors vanish because they must be transverse, traceless, and invariant under permutations and sign changes of the other coordinates. Let λ₁=4π², and λ_*=8π² be the first possible residual Fourier shell for a cubic cell; without that geometric symmetry use λ_*=λ₁.

For the nonlinear scalar bound when K=kI, collect the three unit-load Stokes solutions as columns of U (use d columns in dimension d). Then mean(U)=k I, ∫|∇U|²=d k, and ∫R:U=d k/(d−1). At each nonzero frequency U is transverse in each column. Its trace component along the transverse identity of rank d−1 has squared energy |tr Û|²/(d−1), orthogonal to the transverse traceless symmetric matrix component that pairs with R. The energy spent on the trace component is at least λ₁ d² k² s/[(d−1)φ], because tr U is supported in the pore and has mean d k, so its variance has that volume lower bound. Thus the squared L² norm of the remaining projected component in residual shells is at most [d k−λ₁ d²k² s/((d−1)φ)]/λ_*. Cauchy–Schwarz against R and its energy budget give
```
δ ≥ [d λ_* k/(2G_s(d−1)²)] / [1−λ₁ d s k/((d−1)φ)].
```
If k>0 and q is finite, the denominator is strictly positive by the same energy and pairing inequality; for k=0 the stated bound is immediate. Substitution gives the cubic conclusion.

## 3. A separate diffusion bridge gives exactly half the lower gap in the cubic case

For a normalized isotropic pore diffusion coefficient D, let J_i be the L² projection of e_i into the pore-supported divergence-free class (no H¹ energy), and assemble J. Then mean J=D I and ∫|J|²=dD. Applying the same trace-projection calculation now without spectral weights and the pairing with R yields
```
δ ≥ [d D/(2G_s(d−1)²)]/[1−D/D_max],    D_max=(d−1)φ/(d−φ).
```
The calculation subtracts the mean dD² and the nonzero-mode trace penalty d²D² s/[(d−1)φ] from dD. In d=3 this is the normalized diffusion-versus-compliance hyperbola in the familiar porous complementary-phase specialization; compare [the published scaffold discussion of its three characteristic points](https://pmc.ncbi.nlm.nih.gov/articles/PMC7413610/). It is not asserted as a new result.

For a scalar diffusion coefficient D, the Poincaré bridge to k is k≤D/[λ₁(1−D)]. Indeed ∫e_i·u=∫J_i·u, and subtracting the means gives an L² variance bound since ||J_i−D e_i||²=D(1−D). Substituting the bridge into the previous hyperbola reproduces the last bound of §2 with λ_* replaced by λ₁. Therefore the direct residual/shell approach is stronger **by exactly two in the required compliance gap at fixed k** for a true cubic cell compared with this particular two-step bridge. This does not compare against every diffusion/formation-factor or microstructure-dependent permeability bound, or identify the sharp numerical Pareto boundary.

## 4. A geometric-scale consequence and a simple independently checkable test

For a pore with interface reach ≥ρ, a winding loop in a fixed coordinate direction can be moved into the inner half-reach tube and rounded to a periodic cubic grid of spacing a comparable to a sufficiently small dimensional multiple of ρ. Connect nearby rounded sites by coordinate edges; lifts preserve the original winding, since the entire polygonal path stays within a fixed O(a) distance of the old path by sufficiently fine subdivision. Split the closed grid walk at repeated vertices; some simple cycle has the desired nonzero winding component. It has at most O(a^-d) edges, and local path length in an a-ball is O(a) by the simple grid cycle property. Convolve its vector line current with a smooth bump of radius a; the field stays in the pore, remains solenoidal, and has integer winding as its vector mean. Its gradient is bounded pointwise by O(a^-d), so its energy is O(a^-2d) on the unit cell. Thus a coordinate winding pore has k_i≥c_d ρ^(2d). In 3D this implies a positive compliance gap at least c ρ⁶/G_s for finite hydrostatic compliance. This is a mathematical feature-size consequence, not a claim of a fabrication radius or sharpness.

For one exact geometry check take a circular cylindrical pore of radius r running along z. It has k_z=πr⁴/8, no transverse permeability, and finite q. An explicit hydrostatic trial stress in a surrounding annulus r<t<R<1/2 has radial/hoop stresses a(1−r²/t²), a(1+r²/t²), with a=(1−r²/R²)⁻¹; outside the annulus the horizontal stress is I₂ and inside the pore zero. The axial stress is 1/s throughout the solid. Radial traction matches at both circles, divergence vanishes, and the annular horizontal means equal the volume of the whole enclosing disk after combining with the outer region. Hence the full mean is I. Its exact complementary-energy integral gives an upper bound on q, whereas the derived relation gives q≥q_HS+π² k_z/G_s. The replay encloses both by rational arithmetic and verifies a separate illustrative value of the cubic upper. It does not solve for the cylinder's exact elastic modulus.

Run `python3 check.py | cmp - replay.txt` with standard-library Python. No dataset, experiment, or unverified claims about industrial fluid behavior are used.
