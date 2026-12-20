# Multicomponent spinodal movies: local linear responses can identify all three constitutive matrices

Research draft, author checked; no independent review and no experimental fit.

The [scalar linear gauge](https://github.com/SHIN09-git/microstructure-transport-limits/tree/0661b436cef21f82a2b073c134d4e54c621fc970/spinodal-two-tone-identification) permits arbitrary composition-dependent rescaling of gradient energy and mobility unless one reads a nonlinearity. In a system with at least two independently measured concentrations, the **matrix** linear-response data and the integrability of the thermodynamic Hessian can eliminate that functional ambiguity. The setting is ordinary closed multicomponent conserved dynamics with symmetric Onsager mobility; [Bazant's multicomponent stability equations](https://web.mit.edu/bazant/www/papers/pdf/Bazant_2017_Faraday_stability.pdf) give relevant context, and [Brunk–Egger–Habrich](https://doi.org/10.1088/1361-6420/acca44) address related scalar inverse identification. The result below uses actively measured full response matrices, not only a scalar dispersion curve or uncalibrated microscopy.

## Data and exact identification

Let c range in a connected open set U of d≥2 independent composition coordinates. Let M(c) and K(c) be symmetric positive definite mobility and isotropic-in-physical-space square-gradient matrices. Let H(c)=D²f(c) be the symmetric bulk free-energy Hessian in the same fixed coordinates; it may be indefinite in the spinodal region. Linearization about homogeneous c at spatial wave number k gives the species response matrix
```
L_k(c) = −|k|² B(c) − |k|⁴ A(c),    A=MK, B=MH .
```
Two distinct nonzero wave-number magnitudes recover A,B if the full matrix at each is measured (prepare independent composition perturbations and read all species responses with signs). A dependence of K or M on composition only enters beyond linear order about the homogeneous background. Eigenvalues of L_k alone are inadequate: a constant orthogonal change of all constitutive matrices together changes the matrices in fixed constituent coordinates but preserves every eigenvalue. This already yields counterexamples with constant mobility and gradient energy and rotated quadratic free energies.

Put S=M⁻¹. The observations say SA and SB are symmetric; both A,B are simultaneously similar by S^(1/2) to symmetric matrices. **Assume** the whitened symmetric pair has no common nontrivial invariant subspace at every c. Then the symmetric positive symmetrizer S is unique up to pointwise positive scale. Indeed for another solution S̃, the symmetric matrix S^(−1/2) S̃ S^(−1/2) commutes with both whitened operators. Its distinct eigenspaces would be common invariant subspaces, so it is a scalar. Under the same hypothesis any (possibly indefinite) symmetric solution pair differs by a scalar as a linear-algebra assertion.

Consequently two constitutive models with identical A,B have S₂=s(c)S₁, K₂=sK₁, H₂=sH₁, M₂=M₁/s. The Hessian condition removes the free function **if rank H₁≥2**. Since both Hessians have commuting third derivatives, for every i,j,k the difference identity gives
```
(∂_k s) (H₁)_ij − (∂_i s)(H₁)_kj = 0.
```
A nonzero grad s would imply every column of H₁ was proportional to grad s, contradicting rank≥2. Thus the scale is constant on U. One independent global positive calibration determines it; f itself remains determined modulo an affine function. In a constructive approach one can normalize tr S=1 pointwise, solve the linear symmetrizer system, and infer gradient of log scale from the corresponding Hessian compatibility before integrating. Data not obeying the compatibility do not represent the exact model. For d=2 an example in the spinodal region is M=I, K=[[2,1],[1,2]], H=diag(3,−1). The symmetric pair has no common invariant line.

## Pairwise stability with no derivative of noisy response matrices

On a bounded connected Lipschitz composition domain impose positive uniform mobility bounds, uniform upper coefficient bounds, and a uniform gap in the linear symmetrizer solve: each symmetric trace-zero T obeys
```
||T|| ≤ C [||TA−AᵀT|| + ||TB−BᵀT||].
```
This follows on a compact domain if all constitutive maps are continuous and the pointwise irreducibility stays strict there. Also suppose H_i are uniformly W¹,∞ and at least two of their singular values have a uniform positive lower bound. Fix the global convention ∫ tr S_i to the same known positive value (or an equivalent stable scalar normalization). Then
```
||M₂−M₁||₂ + ||K₂−K₁||₂ + ||H₂−H₁||₂
 ≤ C[||A₂−A₁||₂ + ||B₂−B₁||₂] .
```
The f difference is controlled in H² modulo affine by two successive Poincaré inequalities. This inverse compares two admissible models fitting data, not a claim that every noisy A,B pair admits one.

**Proof.** Set s=tr S₂/tr S₁ pointwise. The gap for model 1 applied to trace-zero S₂−sS₁ bounds it pointwise by the A,B mismatch, since S₂ solves the symmetrizer equations for model 2. Therefore E=H₂−sH₁=S₂ B₂−sS₁ B₁ and K₂−sK₁ are small in L² as well. Since H_i are Hessians, the linear map on grad s with components (∂_k s) (H₁)_ij−(∂_i s)(H₁)_kj equals −(∂_k E_ij−∂_i E_kj) distributionally. It has a bounded Lipschitz pointwise left inverse: injectivity follows from rank≥2 as above, the gap is uniform by compactness in matrices with the stipulated singular-value bounds, and the Gram inverse formula preserves W¹,∞ coefficients. Multiplication is bounded on H⁻¹ by duality, hence ||grad s||_(H⁻¹)≤C||E||₂, with no numerical differentiation of observations. The negative-norm Poincaré estimate on U follows by pairing against an H¹₀ divergence lifting of s minus its mean with norm controlled by L² (the usual Bogovskiĭ estimate). This controls ||s−mean s||₂. The known integral of tr S_i, plus the bound on S₂−sS₁, forces mean s to be within that error of one. Multiplication and inversion on bounded positive definite matrices then give the result.

## Failure modes are real

- With common invariant axes, take diagonal observed A,B, choose independent positive rescalings of the diagonal symmetrizer as functions of their respective composition coordinates, and choose separated one-variable free energies. Both scaled H entries remain Hessian entries, so the functional gauge can persist.
- Irreducibility alone is insufficient when rank H=1. Take M=I, K=[[2,1],[1,2]], H=diag(h(c₁),0), h nowhere zero. The pair is irreducible, yet rescaling H and K by any positive function s(c₁), and dividing M by it, preserves both data and the Hessian property. This is not merely a failure of the constructive algorithm.
- Near a closing gap or near loss of the second thermodynamic singular direction, constants can be large. A finite set of equilibrium compositions, scalar eigenvalues only, or mixtures of unseen species do not meet the measurement assumptions.

Run `python3 check.py | cmp - replay.txt` with SymPy for exact irreducibility and a rank-one dynamic ambiguity. This is a linear-response identification theorem in an ideal scalar-free-energy composition model, not confirmation of thermodynamic parameters for any alloy or journal tier.
