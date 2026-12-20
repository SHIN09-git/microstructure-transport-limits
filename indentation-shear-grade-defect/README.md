# A nonnegative static compliance defect detects shear grading without knowing compressibility

Research draft, author self-checked; no independent review, measured sample or instrument claim. Uses the exact plane-strain half-space model and [complementary energy variables](../indentation-clm-variable-shear-gauge/README.md). The anti-plane response and exact shear inversion are in the [static shear note](../indentation-sh-sharp-nonlinear-resolution/README.md); here only **one common Fourier wavenumber** is used to certify whether shear is graded, in a stated sign/wavelength range. This is not recovery of the full profile from one number.

**Result.** In a smooth depth-graded isotropic half-space put
     
     B(z)=1/(2μ(z)),     a(z)=1/[2(λ(z)+μ(z))].

Assume positive upper/lower bounds on the moduli as needed for coercive complementary energy, bounded B′, known positive lower bound a_min on a, and a homogeneous reference tail for the variational Fourier modes. At a real k>0, denote by C_N,C_T,C_X the normal, sagittal tangential and phase-calibrated cross compliances, and by C_SH the anti-plane shear compliance. Let

     D(k)=C_N+C_T−2 C_X−C_SH.

If B′≤0 (shear modulus nondecreasing with depth), or if k>||(B′)_+||∞/a_min, then D≥0 and D=0 exactly for constant μ. In that regime D is quantitatively comparable, up to fixed constants at the chosen k and stated bounds, to
   
     || k B′ ρ_free ||_(H^1_(0,k))^*²,  ρ_free(z)=exp(−kz)/k,

where H^1_(0,k) has zero trace at z=0 and norm (∫ |ψ′|²+k²|ψ|²)^1/2. This is a **weighted**, wavelength-dependent defect, not a bound that is uniform in buried depths or at the threshold. A shear gradient can be mathematically detectable while practically too small to resolve. If neither condition is known, this note does not claim D has the same sign.

## Complementary decomposition

Use Airy amplitude χ for the sagittal loading N=1, T=−1 (tangential traction amplitude i T). Then χ(0)=1/k², χ′(0)=−1/k. Define
   
     ρ=(kχ−χ′)/2,    h=(kχ+χ′)/2,   r=(χ″−k²χ)/2.

Thus ρ(0)=1/k, h(0)=0, and ρ′+kρ=−r, h′−k h=r. The anti-plane complementary energy for a scalar stress potential ψ with ψ(0)=1/k is
   
     E_SH(ψ)=∫ B (|ψ′|²+k²|ψ|²),

as its divergence-free shear stresses have amplitudes −iψ′ and −kψ. Its minimum equals C_SH/2. For sagittal strains the complementary functional is ∫[A|tr σ|²−B det_H σ], A=(λ+2μ)/[8μ(λ+μ)]. Using σ_xx=k(ρ+h)+2r, σ_zz=−k(ρ+h), σ_xz=−ik(h−ρ), collect terms. One obtains
   
     E_sag(χ)= E_SH(ρ)+E_SH(h)+∫(4A−2B)|r|²
             = E_SH(ρ)+∫ [a |r|²−k B′ |h|²],

since E_SH(h)=∫ B |h′−kh|²−k B′|h|² (zero boundary trace and decay), and 4A−B=a. The sagittal minimum is (C_N+C_T−2C_X)/2 by the mixed traction. For real or complex amplitudes use real parts in cross products.

Now ||h′−kh||²=||h′||²+k²||h||² for h of zero trace. In either stated regime there is c>0 such that the extra integral ≥c||r||²: for B′≤0 take a_min, otherwise take a_min−||(B′)_+||∞/k. Thus D≥0, and equality forces r=0 at the minimizer and ρ to minimize E_SH. Then h=0 and ρ=ρ_free. The anti-plane Euler equation is −(Bρ′)′+k²Bρ=0; on ρ_free it is k B′ρ_free, so equality requires B′=0 everywhere. Conversely that free profile gives both minima for constant B, regardless of λ(z).

## Quantitative defect

Let ρ_* minimize E_SH. By the energy identity, E_SH(ρ)−E_SH(ρ_*) = ||ρ−ρ_*||_(E_SH)^2 for all admissible ρ. At the minimizing sagittal χ, D/2 bounds c||r||² plus this nonnegative energy gap. Also ρ−ρ_free solves (∂_z+k)(ρ−ρ_free)=−r with zero initial data, so ||ρ−ρ_free||_(H^1_k)≤C||r||₂ by the convolution with exp(−kz) and then the differential equation. Therefore ||ρ_*−ρ_free||_(H^1_k)²≤C D. Conversely choosing χ=e^(−kz)/k² gives h=r=0 and ρ=ρ_free, so D/2≤E_SH(ρ_free)−E_SH(ρ_*)≤C||ρ_*−ρ_free||_(H^1_k)². Finally ρ_free−ρ_* has zero trace and solves the uniformly coercive anti-plane operator with residual k B′ρ_free; the energy dual norm is equivalent to the stated weighted Sobolev dual. Combining both comparisons proves the claim. Only the lower margin for a and explicitly bounded B,B′ enter; no λ profile is inverted.

Run python3 check.py | cmp - replay.txt for exact stress-energy decomposition coefficients. The proof does not compare unrelated normal and shear thermomechanical datasets.