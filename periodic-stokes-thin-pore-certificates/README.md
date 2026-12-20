# What exact section histograms and wall area miss in a slender Stokes pore

Author-side research note; not independently reviewed, not experimental validation. The Stokes and lubrication settings are classical. The contribution here is an explicit two-sided resistance certificate in the periodic circular geometry and two exactly matched examples whose quartic resistance corrections differ: fixed-center varying radii, and fixed-radius moving centers.

## Statements

Use viscosity one, period one, and a smooth positive periodic function a. A single circular pore in the unit three-torus has disk radius εa(x) centered at a fixed point transversely. Assume ε max(a)<1/2. The wall is no slip. Let R be the minimum of ∫|∇u|² over periodic no-slip solenoidal fields of unit axial flux. Then Kxx=1/R for the Stokes cell problem. In fact the weak load functional for axial unit body force is ∫u_x, which equals the section flux; scaling and the energy principle give the reciprocal. The no-slip viscous energy ∫2|Du|² agrees with ∫|∇u|² on these fields by integration by parts.

On the unscaled domain Q with radii a, define

    B0 = (8/π) ∫ a^-4 dx,
    B1 = (32/(3π)) ∫ (a')² a^-4 dx,
    B2 = -(1/(9π)) ∫ [(a''/a)² + 39(a'/a)^4] dx.

There are explicit computable C_− and C_+ below such that for 0<ε≤1 in the embedded regime,
    
    B0 + ε² B1 + ε⁴ B2 − C_− ε⁶ ≤ ε⁴ R ≤
    B0 + ε² B1 + ε⁴ B2 + C_+ ε⁶.

They are uniformly bounded on families bounded in C⁴ with a common positive floor. The leading lower bound B0 also holds for every ε. The quartic coefficient is strictly negative for nonconstant a; this does not imply ε⁴R<B0.

There are two smooth circular pores, for every sufficiently small positive ε, with identical radius distributions under uniform x, the same actual (not projected) wall area, the same B1, and different axial Stokes permeabilities. Their normalized resistances differ by a nonzero order ε⁴ term; their actual resistances differ by a nonzero constant to leading order. Both radii lie between uniform positive multiples of ε. The second profile can depend smoothly on ε². The example does not claim an order-one *relative* error, equality of cross-section functions at every registered x, or indistinguishability for pressure/flow measurements.

## Exact variational calculation and error certificate

Write u_x=ε^-2 U and u_perp=ε^-1 W at (x, εz), let r=|z|, and normalize ∫U(x,z) dz=1. The constraint is U_x+div_z W=0; all x derivatives are at fixed z. Flux is constant since U and W have zero trace on the lateral wall. The transformed energy is exactly

    ε⁴ E = ∥∇z U∥² + ε²(∥U_x∥²+∥∇z W∥²) + ε⁴∥W_x∥².

Norms in this section integrate over Q. The obvious reference test fields are

    U0=(2/π)(a^-2−r²a^-4),
    W0=(a'/a) z U0.

They are compatible, no-slip, and unit flux. Axial slice completion gives ∥∇z U∥²=B0+∥∇z δU∥². In radial fields the integral of squared transverse gradient equals the integral of squared transverse divergence (the curl vanishes and the boundary trace is zero); thus the two parts of the second-order energy on the reference are equal and each is (16/(3π))∫(a')²a^-4. No restriction to radial competitors is needed in the lower bound.

For δU=U−U0, δW=W−W0, the cross term at ε² is 2∫G δU where

    ψ=(8/π)a'a^-5 r²,   −Δz W0=∇zψ,   G=−U0,xx−ψ_x.

The integration by parts in z uses div δW=−δU_x, then integrates by parts in x. Moving-wall boundary terms vanish on account of the zero test-field trace, equivalently by zero extension in the test factor. These identities extend from smooth tests by the H¹ trace/integration identities. Set β=(16/π)(a''a^-5−5(a')²a^-6). The polynomial

    V=β(−r⁴/16+a²r²/12−a⁴/48)

has zero slice mean and trace. Since −Δ_z V differs from −G only by a function of x, the constrained completion gives

    ∥∇z δU∥²+2ε²∫GδU = ∥∇z(δU−ε²V)∥²−ε⁴∥∇z V∥².

In particular B2=∥W0,x∥²−∥∇z V∥². A radial integral gives ∥∇z V∥²=(4/(9π))∫Y² and ∥W0,x∥²=π^-1∫(2X²−(8/3)XY+Y²), with X=a''/a−3(a'/a)², Y=a''/a−5(a'/a)². Periodicity gives ∫(a''/a)(a'/a)²=∫(a'/a)^4 by integrating the third power of a'/a, yielding B2 as stated.

For the lower error bound drop the displayed completed square and the nonnegative ε²∥δU_x∥², ε⁴∥δW_x∥². The only remaining signed cross term is −2ε⁴∫W0,xx·δW. With c_P=2 max a, one-dimensional integration on the zero-extended slice along lines gives ∥δW∥≤c_P∥∇zδW∥. Completing the ε²∥∇zδW∥² square gives C_−=c_P²∥W0,xx∥².

For the upper error bound define W1=−z r^-2∫_0^r s V_x(x,s) ds, by continuity at r=0. It is a radial polynomial, with div_z W1=−V_x and trace zero: differentiating the zero mean integral in x gives zero upper-radius integral because V vanishes on the wall. Use the admissible pair U=U0+ε²V, W=W0+ε²W1. Direct substitution yields exactly the three coefficients plus ε⁶(∥V_x∥²+∥∇z W1∥²+2∫W0,x·W1,x)+ε⁸∥W1,x∥². Thus take C_+=∥V_x∥²+∥∇z W1∥²+2∥W0,x∥∥W1,x∥+∥W1,x∥². All norms are integrals of explicitly given fields, including derivatives through a''''. Inverting the positive lower/upper resistance brackets gives certified permeability bounds; use the leading bound if the truncation-based lower endpoint is weaker.

## Histogram, full wall area and B1 matched exactly

Choose a fixed nonnegative nonconstant smooth bump b on [0,1], supported strictly inside the interval. Let H_1=1+αb and H_2=1+βb with 0<α<β. Fill the circle with consecutive blocks of these two shapes; a block of length t uses t^-1 axial rescaling. All block joints have a neighborhood with a=1. Hold total duration of each type at 1/2. For every bounded Borel F, ∫F(a(x))dx is then (∫F(H_1)+∫F(H_2))/2, exactly. This includes equal pore fractions and the full slice area histogram at each common ε, not equality of their ordered sequence.

Specimen P has length lists (2,8,8)/36 and (1/6,1/3). Start Q at (3,3,12)/36 and (1/6,1/3). Both lists for type 1 have equal inverse sum, because 1/2+1/8+1/8=1/3+1/3+1/12=3/4. Their inverse-cube sums differ by 36³(33/256−43/576)=10125/4. Adjust Q by adding u to its first type-1 length and subtracting u from its third; add v to its first type-2 length and subtract v from its second. No type total changes.

Write S_j for each inverse-length sum. The difference of B1 is (32/(3π))∑J_j ΔS_j with J_j=∫H_j'^2 H_j^-4>0. The true surface area is 2πε∑_(j,t) t∫H_j (1+ε²H_j'^2/t²)^{1/2}. Subtract its common leading term and divide by πε³; analytic extension through τ=ε²=0 follows from (√(1+τq)−1)/τ=q/(1+√(1+τq)). At τ=0 the adjusted normalized area difference is ∑M_j ΔS_j with M_j=∫H_j H_j'^2. The ratios M_j/J_j differ strictly: dividing numerator and denominator by amplitude² makes numerator strictly increasing and denominator strictly decreasing for the chosen b. In the two adjustment directions dS_j/d(u or v)=−t_first^-2+t_last^-2≠0. Therefore the Jacobian of the two exact equality constraints is invertible at τ=u=v=0. The implicit function theorem gives (u,v)=O(ε²), preserving all block widths positive. This proves exact equality for finite ε, not just equality of the first two area coefficients.

On a block of length t the quartic resistance coefficient contributes −t^-3/(9π) times ∫[(H_j''/H_j)²+39(H_j'/H_j)^4], which is strictly negative for each bump. The quartic difference for P versus Q(0) is strictly negative by the inverse-cube identity and equality of the type-2 lengths. With (u,v)=O(ε²) this difference stays separated; uniform C_± and B0/B1 exact equality imply ε⁴(R_P−R_Q)=−c ε⁴+O(ε⁶) for explicit c=(10125/(36π))∫[(H_1''/H_1)²+39(H_1'/H_1)^4]>0. Both pore and complement are connected, but their equality constraints do not include full correlation functions or minimum cuts. The identical radius histogram is compatible with equal minimum slice radius, without using it in the proof.

## Stronger registration example: match every transverse slice area and every surface-area density

Amplitude and wall slope are not the only relevant variables even when the *ordered* axial area profile is known. Fix constant radius a>0, replace the transverse center by εb(x), and use horizontal cross-sections (not sections normal to the moving centerline). Let v=b', A=v', and let w=z−b(x). For any fixed smooth periodic b and ε sufficiently small, the resistance coefficients in that geometry are

    B0 = 8/(πa⁴),
    B1 = 12/(πa⁴) ∫|v|²,
    B2 = 4/(πa⁴) ∫|v|⁴ − 1/(6πa²) ∫|A|².

The same two-sided error proof applies. The slice reference is U0=(2/π)(a^-2−|w|²a^-4), W0=vU0, and x derivatives at fixed z are D=∂x−v·∇w. Each pair is compatible and no-slip. Direct disk integrals give ∥DU0∥²=(4/(πa⁴))∫|v|² and ∥∇zW0∥²=(8/(πa⁴))∫|v|². The linear cross term now uses ψ=(8/π)a^-4 v·w, which gives G=−(12/π)a^-4(A·w−|v|²). The zero-mean dipole completion is

    V=(3/(2π))a^-4 (a²−|w|²)(A·w).

Indeed −Δ_z V=(12/π)a^-4 A·w; the constant part of G drops out. Integrating this identity against V gives ∥∇zV∥²=(3/(2πa²))∫|A|². The fields A U0 and v D U0 in D W0 have zero cross term by parity and squared norms (4/(3πa²))∫|A|² and (4/(πa⁴))∫|v|⁴, respectively. This yields the stated B2.

For the upper certificate in this geometry choose any zero-trace correction W1 with div_w W1=f=−DV; an explicit construction avoids relying on an unspecified inverse. The polynomial field w∫_0^1 t f(x,tw)dt has divergence f. Its radial trace h(x,θ) at |w|=a has mean zero in θ because ∫f=0 (V has zero moving slice mean and boundary trace). Add J∇_w[χ(r)P(x,θ)], where J is the positive rotation by π/2, P is a smooth periodic primitive of a h, and χ vanishes near 0, equals 1 near a. The radial trace of this addition is −P_θ/a=−h, and its tangential trace is zero. Thus all prior bounds apply with this W1 and D in place of fixed-z derivatives in the notation w.

For positive integers n, take v_n(x)=s(cos 2πnx,sin 2πnx) for fixed s>0; it admits a smooth periodic primitive b_n. Compare n=1 and 2 in planes x=const. Slice areas are both exactly π ε²a² at every x. The true wall area *per unit x* is

    εa ∫_0^{2π} √(1+ε²(v_n(x)·ν(θ))²) dθ,

where ν=(cosθ,sinθ). It is exactly the same at every x, since all speeds are s. The total centerline length is the same. The global oriented normal area measure is also identical: the oriented normal is proportional to (−ε v_n(x)·ν,ν), and for each θ the angle 2πnx is uniformly distributed under uniform x, including in the area weight. These are statements about true wall geometry, not pixel counts. The quadratic coefficient is the same, but the fourth coefficients differ by the negative curvature term: ε⁴(R_2−R_1)=−2πs² ε⁴/a²+O(ε⁶), so the pair has strictly different axial Stokes permeability for sufficiently small ε. Because the relative gap is small, this is an explicit missing-order result, not a claim of tenfold ambiguity or about perfectly locating the centerline from these data.

Murata et al., [J. Fluid Mech. (1976)](https://doi.org/10.1017/S0022112076001596), is classical prior art on changing centerline curvature and laminar flow. This example claims the exact matching of the stated observations in a planar-slice geometry, not discovery of curved-pipe corrections.

## Relation to prior work

- Manton, [J. Fluid Mech. (1971)](https://doi.org/10.1017/S0022112071002192), derives asymptotic flow and pressure drop in slowly varying circular tubes, including a viscous second-order correction.
- Dange and Rajan, [Physics of Fluids (2025)](https://doi.org/10.1063/5.0285514), develops higher-order axisymmetric profiles at small Reynolds number and addresses periodically constricted geometries; only publisher-available scope, not every coefficient in their paper, was checked here. We claim no priority for the formal asymptotic coefficients.
- Wilkening, [SIAM J. Math. Anal. (2009)](https://doi.org/10.1137/070695447), gives rigorous higher-order periodic lubrication error estimates for two-dimensional planar domains. The bounds above instead concern scalar unit-flux resistance for a three-dimensional circular pore and are obtained by elementary variational completion.

The non-identifiability statement concerns precisely the measured summaries above; it does not extend to inertial flows, texture, or arbitrary porous interfaces. The checker verifies exact polynomial radial integrals, rational geometry constants, and the sign algebra. It is not a numerical PDE solver and does not replace the variational proof.

    sha256sum -c SHA256SUMS
    python3 check.py | cmp - replay.txt
