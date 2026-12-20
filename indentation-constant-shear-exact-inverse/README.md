# Exact normal elastic inversion when the shear modulus is constant

Research draft, author self-checked; no independent review, experiment, or finite load-contact simulation. [Lee, Barber and Thouless](https://doi.org/10.1016/j.ijengsci.2008.08.005) discuss limited sensitivity of indentation to the shape of a continuous elastic grading. This is a special **exact linear elasticity** half-space inverse for a single depth-varying Lamé parameter, with all normal Fourier compliances available on a band. The coefficient dependence is nonlinear but the mechanical equations are small-strain linear. It is not an exact inverse of a single finite-apex load-displacement experiment and does not contradict either their numerical sensitivity observation or the [two-profile first-order nullspace](../indentation-normal-lame-nullspace/README.md).

**Theorem.** In z≥0 let μ>0 be a known **constant shear modulus**, and λ(z) vary subject to uniform physical coercivity and finite bounds. Put r(z)=1/(λ(z)+2μ), known to match a reference constant outside a fixed compact interior depth interval. For normal unit mode traction exp(i kx), k>0, zero tangential traction, the exact normal surface compliance is
   
     C_N(k) = 1/[2μ k (1−2μ k ∫₀∞ e^(−2kz) r(z)dz)].

Thus one normal compliance curve on an open positive wavenumber band identifies λ(z). On a fixed such band with uniform absolute data error ε, for a bounded H^s compact-contrast prior, s≥1 an integer, the optimal L² depth resolution in this restricted class is of order
  
     [log(1/ε)/log log(1/ε)]^(−s),

assuming the admissible prior contains a nontrivial neighborhood of the homogeneous reference. The bounded-band condition matters; no data at arbitrarily high wavenumbers are used. Constants depend on the depth/window and coercivity. The result directly explains why exact uniqueness need not deliver useful depth resolution.

## Exact compliance formula

Write displacement exp(i kx)(iU(z),0,W(z)); denote d=W′−kU and C=U′−kW. When μ is constant, taking the divergence of the equilibrium equation shows p=(λ+2μ)d is harmonic even though λ varies. The decaying Fourier solution thus has p=P exp(−kz), for some constant P. The z component of equilibrium satisfies p′+μkC=0, hence C=(P/μ) exp(−kz). Therefore
   
     W′=kU+r P exp(−kz),     U′=kW+(P/μ) exp(−kz).

At z=0 the shear traction condition is U′+kW=0, so W(0)=−P/(2μ k). The outward normal traction is −[p+2μ kU]=1, so U(0)=−(1+P)/(2μ k). Now (W+U)'−k(W+U)=P(r+1/μ) exp(−kz); multiplying by exp(−kz) and using decay yields W(0)+U(0)=−P ∫(r+1/μ) exp(−2kz). Substitution gives the displayed C_N. Conversely these first-order equations and their independent decaying sum/difference solutions construct the equilibrium solution with these boundary conditions. Physical bounds λ(z)>−2μ/3 uniformly ensure 1−2μk∫r e^(-2kz)≥c>0. For constant λ it reduces to (λ+2μ)/[2μ k (λ+μ)], the conventional normal half-space compliance.

## Sharp fixed-band noise law

On a fixed compact positive band reciprocal conversion of the compliance to the Laplace transform is uniformly Lipschitz both ways under the coercive prior. Remove the known reference r. Because the contrast is supported in a fixed bounded interval the signed Laplace transform is entire, uniformly bounded on any fixed complex compact set. Its difference for two feasible laws is O(ε) on the measured band. The analytic two-constants theorem on a bounded domain with a measured subinterval slit propagates that bound to C ε^τ on a fixed circle about zero, τ>0 (the circle lies in the domain off the slit). Cauchy and expansion of the Laplace kernel give ordinary moments through n at error no more than C^n n! ε^τ. Degree-n orthonormal interval Legendre polynomials have monomial coefficient sums bounded exponentially in n, and Sobolev approximation can be obtained by a cosine parametrization on a slightly larger interval (the contrast vanishes near its ends). Thus a feasible-pair L² difference is bounded by C n^(-s)+C^n n! ε^τ. Choose n a sufficiently small multiple of log(1/ε)/log log(1/ε), proving the upper bound.

For the lower choose O(n) disjoint equal-length cells of size proportional to 1/n in an allowed interior subinterval, smooth rescaled bumps, and coefficients from a vertex of the coefficient cube intersected with the n homogeneous moment constraints of degrees 0,…,n−1. More cells than constraints leave a fixed positive fraction of saturated coordinates. Scale by n^(-s); the perturbation then has H^s uniformly bounded and L² ≥c n^(-s). Cancellation of the first n Taylor terms of exp(−2kz) gives measured-band discrepancy ≤C^n/n! times a bounded L¹ norm. Opposite sign perturbations of r around the positive homogeneous law preserve the material prior for small fixed amplitude. Taking n a sufficiently large multiple of log(1/ε)/log log(1/ε) makes a common ε-accurate data record. The reciprocal conversion λ=1/r−2μ preserves the prior (bounded away from zero, H^s algebra on a bounded interval) and L² size up to constants. Thus the rate holds for the Lamé depth profile, not just its transformed coefficient.

Run python3 check.py | cmp - replay.txt for exact constant-background and first-variation consistency checks. No pressure-contact travel, plasticity, or instrument calibration is modeled.