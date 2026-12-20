# Sharp temperature extrapolation from dissipated-power activation moments

Author self-check; no detector result or new alloy measurement. Complements [the activation-curvature identity](../arrhenius-grain-bound-universal/README.md) and [the exact fixed-fraction bounds](../arrhenius-fixed-fraction-exact/README.md). Motivated by finite-temperature transport predictions in [Heinz et al. (2021)](https://doi.org/10.1016/j.actamat.2021.116940). This is a local-law model test with a fixed microstructure, local positive Arrhenius conductivity, known barriers/support, and no assumed scalar Arrhenius fit to the effective coefficient.

## Sharp finite changes from an anchor

Fix one calibrated inverse-temperature β₀, voltage-driven directional K₀ and its minimizing cell field f₀. Let ν be the normalized distribution of activation barrier under dissipated power a(β₀)|f₀|²/K₀. For every real shift s with model valid,
    [∫e^(sE)dν]⁻¹ ≤ K(β₀+s)/K₀ ≤ ∫e^(−sE)dν.
For the upper use the fixed admissible field f₀ in the energy at β₀+s, rather than assuming its field remains unchanged. For the lower use the fixed normalized divergence-free current J₀=a(β₀)f₀/K₀ in the complementary energy (constraint e·mean J=1) whose minimum is 1/K. This remains valid if local law is a fixed positive definite tensor multiplied by a scalar Arrhenius factor with one barrier at each location; use the corresponding quadratic forms. The lower and upper are both sharp even among scalar materials for the same arbitrary anchor weighted barrier measure: perpendicular and parallel lamination respectively, chosen with geometry/orientation and phase fractions to realize that power measure. For finite-support ν one may set all anchor coefficients equal to K₀ by adjusting local prefactors (then choose volume fractions ν directly), or, with individually known positive anchor coefficients a_i, choose fractions proportional to ν_i a_i for series or ν_i/a_i for parallel, with resulting anchor K₀ determined accordingly. An independently fixed K₀, individually fixed phase values and fixed fractions can prevent simultaneous attainment; the theorem does not optimize that smaller joint class. General measures are limits of finite constructs. These bounds are over finite temperature changes, not just derivatives.

If only μ=E_ν[E] and E∈[l,u] are known, let p=(μ−l)/(u−l). The sharp geometry-independent bounds from K₀ and this data alone are
    1/[(1−p)e^(s l)+p e^(s u)] ≤ K(β₀+s)/K₀
        ≤ (1−p)e^(−s l)+p e^(−s u).
This follows by the convex chord and is attained with the endpoint barrier distribution and the appropriate layers. An effective slope supplies μ, not an unweighted volume histogram.

## Known dissipative variance gives a sharper sharp prediction

Suppose additionally v=Var_ν(E) is known, with 0<v≤(μ−l)(u−μ) and μ strictly interior. Define two two-point distributions L and U:
    L has nodes l and μ+v/(μ−l),   U has nodes μ−v/(u−μ) and u,
with weights chosen for mean μ. These have variance v. For any scalar exponential g(E)=exp(tE), its largest compatible mean is E_U g if t>0 and E_L g if t<0. For example the quadratic Hermite interpolant of g at the interior node of U (matching value and derivative) and at u obeys
    g(E)−p₂(E) = [g'''(ξ)/3!] (E−u)(E−E_int)²,
so gives a global majorant when t>0 and the analogous endpoint choice gives a majorant when t<0. The moment constraints force the polynomial's expectation, which equals the selected two-point measure's g expectation. That measure is admissible, so the bound is exact. Handle v=0, endpoint mean, and maximal v by the corresponding single-point/endpoint limits. Apply each exponential maximum separately in the complementary/primal bounds above; different sharp measures can realize the two endpoints. In the binary-barrier model the variance is already fixed by μ and endpoints, so no further moment is gained. An observed log-curvature is not generally a measurement of v: the field-redistribution term in the variational curvature identity must be accounted for.

## An exact universal complex-temperature strip

For uniformly coercive bounded anchor tensors and barriers in [l,u], shift the common barrier c=(l+u)/2 and set ã_z=A₀ exp[−z(E−c)] for complex inverse temperature z. On |Im z|<π/(u−l) these complex coefficients lie in a strict sector of width <π, with positive real parts after the common shift. The sesquilinear periodic cell problem is therefore coercive and its corrector is holomorphic locally in z (inverse of a holomorphic bounded operator, via a local Neumann series). For real driving vector e the shifted effective response satisfies
    K̃_z=∫ ã_z (e+∇w_z)·e = ∫ ã_z (e+∇w_z)·overline(e+∇w_z),
using complex stationarity with test w_z. The integrand's scalar/tensor energy weights have arguments within |Im z|(u−l)/2 and their real part has positive integral (the field's mean is e). Hence K̃_z does not vanish and its principal log has imaginary part bounded in magnitude by |Im z|(u−l)/2. Recover the real effective log by subtracting cz. On compact substrips and bounded real β intervals the real part is bounded using coercivity and the corrector energy norm; this supports controlled interpolation from in-interval samples with explicit dependence on barrier spread. No extrapolation arbitrarily far on the real axis at fixed noise is promised. If u=l the shifted coefficient is constant in inverse temperature. The strip width cannot be uniformly enlarged: in an equal-volume parallel laminate with two endpoint barriers and equal anchor conductivities, K has a zero at β₀+iπ/(u−l); the analogous series laminate has a pole there. The extrapolation envelopes above are real and do not require solving the complex problem.

## Reproduce
python3 check.py checks exact support/variance quadrature identities and illustrative sharp exponential moment choices. The variational, Hermite and complex arguments are analytic; no inferred phase-temperature curve is promoted to measured evidence.
