# Identical full pole figures and two-point orientation statistics can hide a large exact shear-stiffness gap

Research draft, author self-checked; no independent review, experiment or claim of a new restriction on general elasticity tensors. The [pole-figure note](../texture-pole-figure-count/README.md) identifies when one-point texture determines the Voigt and Reuss averages, as in the classical framework of [Zuo, Humbert and Esling](https://doi.org/10.1107/S0021889892004874). Those averages are not the homogenized tensor. We give an explicit **quantitative**, perfectly bonded, continuum elastic pair with the same complete one-point texture, *all continuous two-point orientation-label probabilities for every translation*, and both labels connected and winding in the measured direction, but unbounded true directional stiffness ratio as constituent anisotropy increases. These are ideal periodic columnar microstructures, not real alloy specifications, damage models, or samples with identical full orientation geometry.

## One cubic crystal and two orientations

Use a stable cubic crystal with stiffness
  
     C_ijkl = λ δ_ijδ_kl + μ(δ_ikδ_jl+δ_ilδ_jk)
             + a∑_p e_(p,i)e_(p,j)e_(p,k)e_(p,l),
     λ=0, μ=1, a=2(L−1), L≥8.

This has positive shear and diagonal strain energies. In orientation A let global z point along crystal [110], global x along [−110], and global y along [001], choosing signs for a proper frame. This is a mirror-symmetric plane-strain orientation: reflection of the displacement across the z=0 plane with the accompanying vector transformation leaves the elasticity tensor unchanged, so the xz,yz antiplane strain block decouples from in-plane strain components. Direct contraction gives antiplane shear coefficients C_(xzxz)=1+a/2=L, C_(yzyz)=1, C_(xzyz)=0. Orientation B is this crystal rotated by π/2 about the global z axis (not a cubic symmetry about [110]), giving the swapped pair diag(1,L).

Take periodic layers/columns independent of z, with label A or B as a function of (x,y) on the two-torus of unit period. For prescribed macroscopic antiplane gradient e_x, averaging a periodic corrector over z cannot increase its convex quadratic energy (coefficients independent of z). The remaining in-plane corrector sectors decouple by the local reflection, hence have no reason to carry any strain. Thus the full three-dimensional effective antiplane modulus in this loading is exactly the two-dimensional scalar cell energy
     
     K_x = inf_v ∫_(T²) (e_x+∇v)·G(x,y)(e_x+∇v),
     
with G=diag(L,1) or diag(1,L) and v periodic. This reduction uses exact elasticity and perfect bonding, not a phenomenological rule of mixtures.

## Exact low-order equivalence and both labels winding

Let b=1/3, δ=1/L and α=1/4+δ/2. Define C as the union of a horizontal band y∈[0,α] and a vertical strip x∈[0,b], *minus* a narrow transverse tunnel through the vertical strip of width δ in y, placed away from the horizontal band. For example center it at y=3/4. The cut does not touch the horizontal band. The fraction is α+b−α b−b δ=1/2. C is connected in the periodic cell and contains the full x-winding horizontal band; its remaining vertical strip pieces both attach to the band around the periodic y direction. Its complement is connected (the main rectangular region plus a tunnel joining its two x edges) and contains a full x-winding loop through the tunnel. Boundary sets of measure zero can be given the natural open-interior convention, which leaves the winding bands and their connectivity intact.

Sample I puts A on C, B on C^c; sample II exchanges the labels. Their full orientation probabilities are identical, hence so are all one-point pole figures and Voigt/Reuss averages. For each real translation r,
     
     E[1_C(x)1_C(x+r)] = E[(1−1_C(x))(1−1_C(x+r))],
     
by half volume, with the two cross word probabilities obtained by subtracting from the fixed marginal 1/2. Thus the entire two-point orientation-label law agrees, not just a finite collection of lags. Both labels remain connected and x-winding in each. There is no claim of matching all higher point probabilities.

## Certified stiffness gap

In sample I, every horizontal full row within the band has x coefficient L. For any periodic corrector its mean x-gradient plus unit driving equals 1 along that line. Jensen and nonnegative energy give K_I≥α L. In sample II take the admissible potential whose gradient plus e_x is e_x/b on the vertical strip x∈(0,b) and zero elsewhere (the x-average is 1). Within this strip the x coefficient is 1 except in the tunnel, where it is L. Therefore
  
     K_II ≤ [1+(L−1)δ]/b,
     K_I/K_II ≥ α b L/[1+(L−1)δ] > L/24.
   
This is a rigorous finite lower bound on the ratio, so L=1000 already furnishes >41.6 in the normalized model, without taking an uncontrolled homogenization or infinite-contrast limit. Real orientations, moduli, manufacturing tolerances and grain geometry are not independently certified by this construction. The role of the tunnel is to prevent the two-point counterexample being explained merely by one phase not winding in the measured direction. The tunnel width shrinks with anisotropy in the stated family; no claim is made at fixed linewidth across L→∞.

Run python3 check.py | cmp - replay.txt for exact rational cross-section volume, winding-band clearance, elastic rotation components and ratio lower bounds.