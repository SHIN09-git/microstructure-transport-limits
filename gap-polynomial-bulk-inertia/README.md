# Recovering bulk density from 4, 3, or 2 gaps without identifying the wall layers

Author-self-checked planar inverse-model note. Parallel infinite plates, tangential linear shear and calibrated tractions per area are assumed. Real-world rheometer inertia or edge flow is not included. [Yoshimura–Prud'homme](https://doi.org/10.1122/1.549963) use multiple gaps to correct apparent slip, and [the original oscillatory sliding-plate inertia model](https://www.sciencedirect.com/science/article/abs/pii/S037702579900004X) examines inertia as a measurement correction. Here the inertia slope is used as the signal, and the number of gaps is proved necessary in each of three separate scalar protocols for arbitrary unknown wall layers. Neither a density-measurement experiment nor journal novelty is claimed.

## Assumptions and readouts

At gap H, the left and right coatings have unknown but fixed thicknesses δ_L and δ_R and arbitrary fixed-in-gap viscosity and density profiles (profiles at the right wall are indexed by distance to that wall). The intervening bulk has thickness h=H−δ_L−δ_R>0, viscosity μ_b and density ρ_b, both unknown. DC viscosities and density are positive and bounded above and away from zero. Constant nonnegative real Navier slip may also appear at either wall and the two wall mobilities need not agree. Allow, for the exact first-slope results, frequency-dependent complex viscosities and slip mobilities analytic at s=0, real for real s near zero, with coefficients and layer profiles independently fixed across gaps; densities are real, frequency independent. In a layer require analyticity in L∞ and positive lower bound at DC. The operator is (μ_s u')'=sρu in fluid, with true homogeneous bulk at each s. Step changes between layers are allowed. Analyticity near zero of the response follows from the finite-interval first-order ODE transfer and the boundary slip equations, whose static denominator is strictly positive.

Write Λ_H(s) for the two-wall velocity-to-outward-shear-traction matrix. Let e=(1,0), u=(1,1). DC one-wall relative shear determines the total resistance R(H)=1/(e^TΛ_H(0)e)=H/μ_b+constant, so any two distinct gaps determine μ_b. The three alternative dynamic scalar measurements are:
1. A(H)=R(H)^2 [e^T Λ_H'(0)e], drive and read the left wall, right wall fixed.
2. C(H)=R(H) [e^T Λ_H'(0)u], drive both walls equally, read left traction only.
3. D(H)=u^TΛ_H'(0)u, drive both equally, read the sum of tractions.

These recover density with respectively four, three, and two distinct gaps; for equally spaced step d the exact formulas are
```
rho_b = mu_b^2 / (2 d^3) * Delta_d^3 A
rho_b = mu_b   / (d^2)   * Delta_d^2 C
rho_b =                 1/d * Delta_d D
```
For nonuniform gaps use the highest coefficient from ordinary interpolation in H. Each statement allows shared DC shear measurements for R; the gap lower bounds concern the stated dynamic scalar individually, not mixtures of channels or complete nonzero-frequency curves. The total-traction identity can alternatively be seen directly as integrated momentum conservation at first order.

## Cancellation and optimality

Let r be the resistance distance from the left **actual wall**, including left slip, using dr=dy/μ_0. The DC e field is (R−r)/R and the u field is exactly 1. At fixed Newtonian viscosity and slip, differentiating the weak problem yields Λ'_H(f,g)=∫ρ U_f U_g dy for the two DC fields. For analytic μ_s and B_s the additional first derivative for any f,g is precisely the derivative of the zero-inertia response Λ^(0)(μ_s,B_s), by the chain rule in the independent inertial parameter λ of (μ_s U')'=λρU. This static form is (f_L−f_R)(g_L−g_R)/R_s. Hence it vanishes identically whenever one drive is u; for A it contributes only −R'_s=-B'_L−B'_R+∫μ'_0/μ_0² dy, affine in H. The mobility derivative is well-defined also at B(0)=0 because the ODE transfer multiplies matrices (1,B;0,1) and never divides by B.

The inertial parts of A,C,D are ∫ρ(R−r)^q dy with q=2,1,0, respectively. On the right layer R−r is a fixed function of distance to that wall. In the bulk it ranges linearly from the fixed right-coating-and-slip resistance S_R to S_R+h/μ_b; the integral is
```
rho_b mu_b / (q+1) * [(S_R + h/mu_b)^(q+1) - S_R^(q+1)].
```
On the left layer R−r=A_L(y)+h/μ_b for a fixed function A_L; its integral is polynomial in h of degree at most q. Thus the only term of degree q+1 is the bulk term and its coefficient is ρ_b/((q+1) μ_b^q); shifting h by a constant to H leaves it unchanged. No equality of the two wall layers, density calibration of them, or determination of the slip lengths is required.

To see necessity with only q+1 dynamic gap values, take no slip and constant global viscosity μ_b, buffer thickness δ_L>0, fixed right layer. Start with strictly positive constant density, change bulk density by small v, and compensate by a density perturbation supported in the left layer. Its added response is ∫_left δρ(y)(H−y)^q dy/μ_b^q, an arbitrary real degree-≤q polynomial: choose q+1 disjoint smooth bumps centered at distinct points and sufficiently narrow that their moment matrix is invertible (its normalized limit is Vandermonde). Interpolate minus the known bulk contribution at the q+1 observed gaps. Coefficients are O(v) with fixed gaps and bumps, so positivity survives for small v. With fewer gaps similarly interpolate. All DC data stay exactly equal, while ρ_b differs. This argument even gives a smooth compensating *left-layer* perturbation; possible jumps at bulk/layer transitions are permitted by the assumed model.

## A finite-frequency error bar (Newtonian version)

For fixed viscosity and fixed slip, let M≥∫ρ be a known upper mass bound at each gap and K=M R/4. The Dirichlet Green operator in resistance coordinate has |G|≤R/4. Neumann expansion using U_s=U_0−s G(mU_s) gives absolute Taylor coefficient bound M K^(k−1), k≥1, for f^TΛ(s)g when the maximum absolute value of each boundary drive is ≤1. The identity ΔΛ=s∫m U_s^g U_0^f gives this bound directly; it applies to whichever of e^TΛe, e^TΛu, u^TΛu is measured. Since coefficients are real, using Im Λ(iω)/ω estimates its first derivative with bias at most M(Kω)^2/(1−(Kω)^2) whenever |Kω|<1. Add ε/ω for deterministic absolute torque-transfer error ε. Propagate through the known factors R²,R,1 and interpolation; for equally spaced order q+1 the sum of absolute difference weights is 2^(q+1), prior to the corresponding density scale. This explicit error bar assumes exact DC resistance and gap calibration and a common ω; if they are uncertain they must be propagated separately. It does not apply unchanged to arbitrary analytic viscoelasticity with unknown higher derivatives or prove experimental feasibility.

## Replay

`python3 check.py | cmp - replay.txt` uses rational, unequal fixed wall layers, unequal slip, and exact interpolation with the three protocols. It also builds exact two different bulk densities with coincident dynamic slopes at three diagonal-read gaps. Real arithmetic examples certify the model equations, not equipment performance.
