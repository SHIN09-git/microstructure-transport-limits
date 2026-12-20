# The normal-only graded Lamé nullspace is detected quadratically but aliases opposite profiles cubically

Research draft, author self-checked; no independent review or experiment. This develops the [first-order normal nullspace](../indentation-normal-lame-nullspace/README.md) and supplies a numerical **synthetic** check of the full variable-Lamé static Fourier boundary-value problem. It uses a fully available surface normal-compliance mode, not a fitted indenter curve or a material model including plasticity. [Lee, Barber and Thouless](https://doi.org/10.1016/j.ijengsci.2008.08.005) provide the graded-indentation motivation. Their numerical comparisons and the exact results here answer different levels of the inverse.

Let C_t(k) be the normal surface compliance of a traction (wavenumber k>0) for a pair of Lamé profiles (λ₀+t δλ, μ₀+t δμ) about a homogeneous positive background, with smooth interior-supported perturbations and t small enough for coercivity. Take one of the nonzero first-order null profiles from the companion (i.e. the first variation vanishes at all k). Then for **every** k>0 and every nonzero admissible t,
     
     C_t(k)>C_0(k).
     
More precisely C_t(k)−C_0(k)=t² Q_k+O(t³) with Q_k>0, and C_t(k)−C_(−t)(k)=O(t³). We do **not** assert the cubic coefficient is always nonzero, or that normal compliance is injective for nonlinear pairs. In particular opposite admissible profiles can remain much more difficult to distinguish than either is from the background.

## Proof by an exact variational identity

For fixed k, write the positive self-adjoint static energy operator as A_t=A₀+tB (with Hermitian mode energies and depth over z>0), the unit normal load as ℓ, and u₀=A₀^(-1)ℓ. The exact twice-resolved identity is
   
     C_t−C₀ = −t⟨u₀,Bu₀⟩ + t²⟨Bu₀,A_t^(-1)Bu₀⟩.

The first term is zero by the nullspace definition. The quadratic term is strictly positive unless Bu₀ is zero as a force functional. To rule this out for any nonzero compact Lamé pair, use normalized strains from the companion, with depth t_k=kz and β=μ₀/(λ₀+μ₀). Put f=δλ and g=δμ. After removing the common nonzero exponential/amplitude, the normalized perturbation stresses are σ_xx ∼ β(f+g)−t_k g, σ_zz ∼ β(f+g)+t_k g, σ_xz ∼ −i t_k g. If Bu₀ vanishes, the two equilibrium residuals vanish; dividing the horizontal one by i gives
   
     kβ(f+g)−k g−t_k g′ = 0,
     β(f′+g′)+k g+t_k g′−kβ(f+g) = 0.

Thus (f+g)'=0, which by compact support implies f+g=0. The first equation then forces (z g)'=0, so g=f=0. As a result Q_k=⟨Bu₀,A₀^(-1)Bu₀⟩>0. Expanding the inverse A_t^(-1) at t=0 gives the two orders, with constants locally uniform on compact positive wavenumber bands by uniformly coercive mode energies. The two-sign comparison eliminates the even-order term by construction; it does not prove an exact pair of equal nonlinear spectra.

## Reproducible nonlinear static solve

The example uses λ₀=μ₀=1, g=(1−((z−0.5)/0.3)^2)^4 on [0.2,0.8], zero outside, and f=−g−(z²g)″/(2β²), β=1/2. This bump has ample endpoint matching for the first variation and the weak problem. For the actual finite t it integrates the four-state system for (U,W,P,Q), with shear stress iP, normal stress Q. In each layer the displacement is exp(i kx)(iU,0,W), and equilibrium and constitutive law give
   
     U′=P/μ−kW,   W′=(Q+λkU)/(λ+2μ),
     P′=[4μ(λ+μ)/(λ+2μ)] k²U−[λ/(λ+2μ)]k Q,    Q′=kP.

The two exact homogeneous decaying modes initialize the solution at z=0.8, so there is no artificial bottom boundary at finite depth. Integrate back to the surface and choose their combination with P=0,Q=−1. Compare ±0.001 and ±0.0005 at k=0.7,1.2,2.3. Halving the grading amplitude divides the mean normal displacement excess by approximately four; the opposite-profile difference decreases by approximately eight in this particular example. The simultaneous cross derivative under the same normal load is compared with its first-order integral from the companion. The ODE checks are numerical, not interval certified, and the analytical sign/order proof above does not rest on their tolerances.

Run python3 check.py | cmp - replay.txt with NumPy and SciPy installed (checked with SciPy 1.17.0). The output is deliberately rounded and includes numerical tolerances.