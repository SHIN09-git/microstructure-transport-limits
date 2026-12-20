# Exact normal-only gauge and one lateral calibration when the unknown shear modulus is constant

Research draft, author self-checked; no independent review, finite-contact simulation or measured data. This is the **nonlinear coefficient** continuation of the [constant-shear normal inverse](../indentation-constant-shear-exact-inverse/README.md) and the [graded two-profile linearized cross-channel result](../indentation-normal-lame-nullspace/README.md). Small-strain static isotropic elasticity still governs the half-space. We now assume μ is spatially constant but its value is *unknown*, and λ(z) varies. The reference value of λ is not separately given unless explicitly noted. Full boundary Fourier curves are overgranted relative to ordinary indentation. The analogue with material grading effects is discussed by [Lee, Barber and Thouless](https://doi.org/10.1016/j.ijengsci.2008.08.005).

**Theorem.** Normal load and normal displacement at all wavenumbers determine only the profile
  
     G(z)= μ−μ²/(λ(z)+2μ)= μ(λ(z)+μ)/(λ(z)+2μ).

Consequently there are exact one-parameter families of genuinely different positive elastic Lamé profiles with identical normal response **at every wavenumber**, including strictly graded examples and not merely first-order perturbations. But from one nonzero known normal Fourier load, add a lateral displacement measurement in the longitudinal horizontal direction with its phase. Then

     C_N(k)−C_X(k)=1/(2μ k),

where C_X is defined as the real amplitude after removing the i spatial phase. This exact formula fixes μ independently of how deeply or strongly λ is graded, and the normal band then determines λ. No separate shear load is needed. This identity is for spatially constant μ and cannot be silently used for a varying shear profile.

## Exact gauge and admissible profiles

From the normal compliance formula of the companion, with s=2k,

     [2k C_N(k)]^(-1)=s∫ exp(−sz) G(z)dz.

Thus any admissible choice of μ leading to the same G gives the same data. Conversely analytic uniqueness of the Laplace transform on a band identifies bounded G that is constant at large depths (subtract the limiting constant, or use uniqueness of the finite exponentially tilted signed measure and analytic continuation on Re s>0). The full curve therefore determines precisely G, not any particular parameterization by λ and μ. For a smooth bounded positive G with sup G<4 inf G, pick μ strictly in (sup G,4 inf G) and set
   
     λ(z)= μ²/(μ−G(z))−2μ.

The inequalities G<μ and G>μ/4 guarantee finite λ and 3λ+2μ>0 uniformly when μ is separated from the endpoints. Varying μ changes both the shear modulus and the depth profile λ, preserves the normal data, and retains any smooth interior support of the grading relative to its new constant baseline. If a known λ value at a known depth or the known deep reference is supplied independently, it pins μ: at fixed λ the expression μ(λ+μ)/(λ+2μ) has derivative [λ²+2λ μ+2μ²]/(λ+2μ)²>0 throughout the physical range. Hence that extra prior also breaks the gauge, and examples here must not be claimed when both reference constants are already independently measured.

## Why one phase-sensitive lateral observation suffices

For the imposed unit normal traction exp(i kx), write displacement exp(i kx)(i U,0,W) and p=(λ+2μ)div u=P exp(−kz), as in the exact constant-μ derivation. At the surface zero tangential traction gives W(0)=−P/(2μ k); unit outward normal traction gives U(0)=−(1+P)/(2μ k). Subtract to obtain the identity with C_N=W(0), C_X=U(0). The sign and i phase matter: taking only magnitudes for arbitrary heterogeneous experiments is not justified. For stable bounded calibration at one fixed k, if μ stays in a fixed positive compact interval then the reciprocal map from C_N−C_X to μ is uniformly Lipschitz. Subsequent recovery of λ from G still incurs the severe depth-conditioning in the companion. This result does not estimate displacement sensitivity of a real lateral detector.

Run python3 check.py | cmp - replay.txt for exact rational genuinely graded profiles with two choices of μ, identical sampled G and different cross calibration.