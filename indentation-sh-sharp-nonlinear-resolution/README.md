# Sharp nonlinear depth resolution for static shear compliance on a finite wavenumber band

Research draft, author self-checked; no independent review or measured data. This supplies the missing upper bound in the [nonlinear static shear lower-bound note](../indentation-sh-shear-nonlinear-lower/README.md). The forward model is static anti-plane elasticity in a graded half-space, not dynamic Love-wave dispersion, the full elastic-pair inverse, or standard normal indentation. The Jost/Schrödinger formulation is classical (compare [Simon, Ann. Math. 150, 1029–1057](https://annals.math.princeton.edu/1999/150-03/p07)); the quantitative argument below transfers two depth derivatives without losing them in the final physical shear-modulus estimate.

**Theorem.** Assume positive shear profile μ with fixed upper/lower pointwise bounds, independent known reference μ₀ in a surface collar and beyond depth B, and its compact contrast uniformly bounded in H^r, integer r≥4. Observe the nonlinear-in-coefficients static shear compliance on a fixed compact positive band with an open interior, to absolute deterministic error ε. The sharp worst-case L² resolution of the physical μ is

     [log(1/ε)/log log(1/ε)]^(-r)

for priors containing a neighborhood of the reference (just the upper bound for arbitrary subclasses). The lower, already proved via antipodal matching of entire endpoint traces in the companion, holds even for r≥3. We make no r=3 upper claim here.

## A compact Laplace transform from the Wronskian

Write s_i=√μ_i, q_i=s_i″/s_i, so q_i is compactly supported away from both ends of [0,B] and uniformly in H^(r−2). Let w_i(z,k) be the decaying Jost solution of w_i″=(k²+q_i) w_i, w_i=e^(−kz) for z≥B. The surface compliance is C_i=w_i(0)/(−μ₀ w_i′(0)). On the band C_i is uniformly between the homogeneous compliances 1/(μ_max k),1/(μ_min k) by variational monotonicity, so the logarithmic derivatives w_i′(0)/w_i(0) differ by O(ε) for two feasible profiles. The endpoint w_i themselves are uniformly bounded there by the ODE. Therefore their Wronskian, equal up to the fixed sign below to a weighted depth contrast, is O(ε) on the band:

     W(k)=w₁(0)w₂′(0)−w₁′(0)w₂(0)=∫₀ᴮ f(z) w₁(z,k)w₂(z,k) dz,
     f=q₁−q₂.

The equality comes from differentiating the Wronskian and its zero beyond B. We now build the compact Laplace density explicitly to avoid assuming the meromorphic measured compliance is entire.

For each q_i use w_i=e^(−kz)+∫_z^(2B−z) K_i(z,y)e^(−ky) dy. In coordinates α=(z+y)/2, β=(y−z)/2, the kernel is obtained by the Volterra equation
     
     K(α,β)= (1/2)∫_α^B q(v)dv + ∫_α^B∫₀^β q(a−b)K(a,b) db da .
     
It has a uniformly convergent iteration (nested integrals in two separately ordered variables), and satisfies K_zz−K_yy=q(z)K, K(z,z)=(1/2)∫_z^B q, K(z,2B−z)=0. Direct differentiation and integration by parts give the stated Jost representation: the diagonal derivative contributes q(z)e^(−kz), while the interior differential identity supplies q(z) times the integral; terminal data match the free decaying mode. Since q vanishes in a common collar at B, the kernel vanishes for α near B, so its extension by zero to y>2B−z is smooth to the needed order. Put m=r−2≥2. Uniform H^m in one dimension bounds q and q derivatives through order m−1 in L∞. For pure α or β derivatives through order m, differentiate the respective first partial of the Volterra equation: α gives a single β integral and the differentiated diagonal primitive, β gives a single α integral. Both use only q derivatives through m−1 and lower K derivatives. Mixed derivatives follow directly from K_{αβ}=−q(α−β)K. This gives uniformly bounded C^m on the closed triangle (understood from inside at y=z). This regularity does not require q derivative of order m in L∞.

Use the zero-extended kernels for y≥z. Multiplying the two representations and collecting t=(sum of the two Laplace coordinates)/2 yields
     
     W(k)=∫₀^(2B) exp(−2kt) H(t)dt,
     H(t)=f(t)+∫₀ᵗ A(z,t) f(z) dz,

with f extended by zero and
     
     A(z,t)=2(K₁+K₂)(z,2t−z)+2∫_z^(2t−z) K₁(z,y)K₂(z,2t−y)dy,   t≥z.

Only z≤B matters; the kernels can also be taken zero near z=B and beyond. Thus A is uniformly C^m from inside its triangular domain and H has uniformly bounded H^m norm: differentiation of the Volterra integral through order m brings integrals of bounded kernel derivatives plus boundary terms involving f derivatives only below order m. No exact measurement of H or the kernel is assumed; this is a pairwise stability estimate.

## Small moments control the physical profile, without two lost powers

By applying the two-constants theorem to the compact Laplace transform W on a bounded complex domain slit along part of the data interval, and Cauchy on a small fixed circle about zero, moments of H through order n are bounded by C^n n! ε^τ for some τ>0. Project H and an arbitrary H² test onto degree-n Legendre polynomials on [0,2B]. The low coefficients of H are bounded by the same expression up to an exponential factor, since the Legendre monomial coefficient sums are exponential. In the high part, polynomial approximation in L² gives O(n^(−m)) for H and O(n^(−2)) for the H² test. To see the approximation estimate one may use the derivative orthogonality of Legendre polynomials under the weight (1−x²)^j: integration by parts j times (no boundary terms from this weight) bounds the squared L² Legendre tail by C n^(−2j)||f^(j)||² for integer j, extended by Sobolev density. Orthogonality therefore bounds the high test pairing by O(n^(−r)). Choose n proportional to log(1/ε)/log log(1/ε) with a sufficiently small constant; this bounds the dual H² norm of H at the claimed rate.

The critical two-derivative transfer is as follows. Write P_g(t)=∫₀ᵗ(t−z)g(z)dz. The adjoint of P maps L² to H², so ||P_H||₂ is at most C||H||_(H²)^*. Also
     
     P_H(t)=P_f(t)+∫₀ᵗ B(z,t) f(z) dz,
     B(z,t)=∫_z^t (t−y) A(z,y)dy.

Both B and B_z vanish at z=t, and P_f,P_f′ vanish at z=0. Integrating twice by parts in z gives P_H=P_f+∫₀ᵗ B_zz(z,t)P_f(z)dz. The kernel is uniformly bounded by the C² bound on A. A bounded-kernel Volterra inverse has uniform L² norm by the factorial bounds for successive integrations. Hence ||P_f||₂≤C||P_H||₂.

Finally a=s₁−s₂ solves a″=q₁ a+ f s₂ with zero Cauchy initial values in the shared surface collar. Its integrated equation is another bounded Volterra equation, now with forcing P_(f s₂). Integrating by parts twice shows P_(f s₂)(t)=s₂(t)P_f(t)+∫₀ᵗ[(t−z)s₂″(z)−2s₂′(z)]P_f(z)dz. Thus ||a||₂≤C||P_f||₂, and ||μ₁−μ₂||₂≤C||a||₂ by fixed bounds. Combining the estimates proves the upper modulus, matching the companion's actual nonlinear lower. The use of an H² dual at the Laplace stage is essential: merely estimating q in L² would lose two powers of the logarithmic rate relative to shear modulus.

Run python3 check.py | cmp - replay.txt for a rational Volterra primitive-transfer identity. The continuum inverse is analytical; the checker is not a reconstruction of an experimental shear profile.