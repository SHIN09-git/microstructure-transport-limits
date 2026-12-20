# Two complex readings can constrain shape fraction without reconstructing a spectrum

Author self-check, pilot experiment-design theorem for ideal electrochemical bounded diffusion, not real device performance or experiment. Uses the [slab/sphere linear equivalence](../bounded-diffusion-geometry-equivalence/README.md) and [full-transfer ambiguity bounds](../bounded-diffusion-slab-fraction-gauge/README.md). Classical channel kernels are those of [Song–Bazant](https://doi.org/10.1149/2.023301jes). Only uncoupled parallel slab and sphere channels with common imposed calibrated boundary concentration, no unremoved kinetics/capacitance, and a known diffusion-length window [a,b]⊂(0,∞) are allowed. Common known diffusivity makes weighted fractions equal true active surface fractions; without that, all fractions below are area-times-sqrt(D) weighted.

Let weighted total area A>0, sphere area S, and slab area A−S. Put B=∫ τ^(-1) dν_s, the negative of the high-frequency admittance constant. Let active volume V=∫τ dν_s/3 + ∫τ dν_l, equivalently the low-frequency slope. The sign contrast between Y(s)=A sqrt(s)−B+… and the low slope can be measured without assigning a detailed particle-size distribution.

## Exact sharp region from the three scalars

If B>0, the admissible S are exactly those satisfying

    a B≤S≤min(b B,A),
    a(A−S)+S²/(3B) ≤ V ≤ b(A−S)+[(a+b)S−ab B]/3.

If B=0, positive lower τ implies S=0 and feasibility requires aA≤V≤bA. The proof for B>0: with sphere inverse moment fixed, its first moment C_s belongs to [S²/B,(a+b)S−abB]. The lower end is attained by monodisperse τ=S/B from Jensen/Cauchy–Schwarz, the upper by a two-endpoint mixture from τ+ab/τ≤a+b. Convex interpolation keeps both S and B fixed and attains every intermediate C_s. The slab first moment C_l fills [a(A−S),b(A−S)] independently, and V=C_s/3+C_l. Necessity and sufficiency follow. This is sharp given only the three exact summaries, not necessarily sharp among data from a whole exact curve. With convex interval constraints on A,B,V one can optimize outer fractions by bisection/second-order cone feasibility: impose S²≤B C_s, C_s≤(a+b)S−abB, the linear area/moment constraints above, and the V relation; trial fraction constraints are linear in A,S. No noisy analytic inversion is needed for this inference.

## Certified boxes from one high and one low complex observation

High: s=iω, x=sqrt(s)=(1+i) t, t=sqrt(ω/2). For both types, expanding tanh/coth at q=exp(−2τx) gives

    Y(iω)=A(1+i)t−B+R,
    |R| ≤ K A,  K=2|x|/(exp(2at)−1).

For reported y with deterministic complex-disk error ≤ε, choose t>K. From the imaginary component obtain
A_min=max(0,(Im y−ε)/(t+K)), A_max=(Im y+ε)/(t−K), provided consistent. Then B differs from Im y−Re y by at most sqrt(2)(ε+K A_max), by the norm of the complex functional. Intersect B with nonnegativity. These are finite-frequency generalized Warburg estimates with a true geometry-dependent remainder rather than treating the high asymptote as exact.

Low: with first Dirichlet diffusion rate λ≥λ_min=π²/(4b²) for either geometry (slab Dirichlet face/Neumann center, sphere radial Dirichlet), spectral expansion of the bounded domain gives

    Y(s)/s = ∫ λ/(λ+s) dσ(λ),  σ(total)=V.

Indeed U_s= (−DΔ)(−DΔ+s)^(-1)1 in the volume Hilbert space with homogeneous Dirichlet active-boundary perturbation, and total uptake is s∫U_s. Therefore Im Y(iω)/ω is between V/(1+(ω/λ_min)²) and V. A reported complex reading with absolute error ε gives V_min=max(0,(Im y−ε)/ω) and V_max=(1+(ω/λ_min)²)(Im y+ε)/ω. Combining these independently conservative boxes gives valid geometry intervals even if errors are simultaneously adversarial. Their width depends on the actual frequency window, metrology, and validity of the assumed response class; **these are not trust estimates for unknown battery data**.

## Synthetic screen

For a=1,b=2, take spheres weight 0.7 at τ=1.1 and slabs weight 0.3 at τ=1.8. Evaluate the ideal kernels at dimensionless high ω=32, low ω=.03, using hypothetical error budgets .001 and .00005 respectively. The formulas enclose A within [0.998,1.001], B in [0.628,0.643], and V in [0.794,0.800]. Even the simple necessary linear parts then certify the slab fraction lies inside **[20.9%,37.3%]** without fitting any rates (the true synthetic fraction is 30%). The rounded bounds are conservative; this example does not claim a globally optimal two-frequency design.

Run `python3 check.py | cmp - replay.txt`. It checks the exact scalar constraints and the illustrative complex calculations; the proof supplies the continuum and error validity.
