# Finite thermal measurement schedules can be matched by pure Fourier conduction

Author-checked research note; not peer reviewed.

Fix any positive k₀ and volumetric heat capacity C and a finite schedule of pairs (q,ω), q≥0, ω>0, where q is squared lateral wavenumber and s=iω. Duplicate pairs can be discarded. For any open bounded depth interval I⊂(0,∞), the impedance vectors of pure Fourier halfspaces with k−k₀ smooth and compactly supported in I, and with C unchanged, contain a neighborhood of the constant halfspace vector. The perturbation can be made arbitrarily small in any prescribed finite Cʳ norm by shrinking the data neighborhood. Consequently, for all sufficiently thick homogeneous Fourier coatings of conductivity k₀ and capacity C in front of a fixed homogeneous Cattaneo halfspace, the measured coated impedance vector is *exactly* realized by a pure Fourier halfspace from this class.

## Local open image

Let u be the decaying solution of −(ku′)′+(kq+Cs)u=0, normalized by −k(0)u′(0)=1. The impedance is u(0). The constant coefficient solution is exp(−αz)/(k₀α), α²=q+Cs/k₀, Re α>0. For real compactly supported conductivity variation v, differentiating the reciprocal complex-bilinear weak formulation gives

    Dz[v] = −∫ v[(u′)²+q u²] dz
          = −[(α²+q)/(k₀²α²)] ∫ v(z) exp(−2αz) dz.

No complex conjugate enters this differentiation. This numerator and denominator are nonzero for ω>0. The m selected roots are distinct with positive imaginary parts, and their conjugates are all distinct from them. The 2m exponentials with these roots and conjugates are independent over the complex numbers on I: at one interior point the derivatives of orders 0,…,2m−1 give a Vandermonde matrix with nonzero column factors. Consequently the real and imaginary components of Dz are independent real linear functionals on real test functions in I. Indeed, a linear relation would make a real smooth exponential combination vanish distributionally on I, hence pointwise. The differential is onto, so choose 2m test functions giving an invertible real Jacobian.

Restrict k to the finite span of these variations about k₀. It stays positive in a neighborhood. Transfer solutions of the first-order flux-temperature ODE depend smoothly on the coefficients in this parameterization and are matched to the explicit decaying tail. Neither the tail-normalized flux at zero nor the solvability determinant vanishes: a decaying solution with zero flux is zero by the real part of the integrated energy identity (with conjugation for this separate identity). The finite-dimensional inverse function theorem now gives the claim.

## Coated substrate

For each schedule entry the homogeneous Fourier layer characteristic impedance is z₀=1/(k₀α). Its thickness-d transform of the substrate impedance Z is z₀[Z+z₀ tanh(αd)]/[z₀+Z tanh(αd)]. Both z₀ and the substrate Z have positive real part at these frequencies. For the Cattaneo model the flux law coefficient is k/(1+iωτ) with positive real part, and the energy identity gives this positivity. Thus the denominator limit z₀+Z is not zero and the coated vector converges to the homogeneous Fourier vector. The local open image gives the exact equality claimed above. Equivalently the Fourier substitute can be constant arbitrarily close to the free surface and at all sufficiently great depth.

This complements, rather than contradicts, the persistence of a supercritical nonreal branch through finite homogeneous Fourier layers in the [companion note](../cattaneo-finite-fourier-front-fingerprint/README.md): full exact analytic response and any preassigned finite response vector contain different information. This construction does not prove a uniform thickness for parameter-dependent schedules, adaptive interrogation, or any given bound on coating thickness. It is not a fit to experimental data, nor a statement about every uncertain geometry.

Replay: python3 check.py | cmp - replay.txt. The standard-library checker confirms the Vandermonde identity by independent determinant expansion in rational complex arithmetic for an example with three distinct modes, and checks that the derivative prefactors are nonzero. It supplements, not replaces, the general proof.
