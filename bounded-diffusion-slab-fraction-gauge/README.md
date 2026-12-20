# Exact slab fractions from the diffusion gauge: sharp finite-size-window bounds

Author self-check; mathematical idealization, no device calibration, priority or physical geometry reconstruction claim. Under the [ideal slab–sphere parallel model](../bounded-diffusion-geometry-equivalence/README.md), full exact linear transfer identifies η=ν_s+2D2 ν_l−ν_l, with D2 the pushforward under doubling diffusion length. Here ν_s and ν_l are the respective nonnegative weighted areas; common known D converts them to geometric active area, so their fractions are unchanged. A cylinder contribution can first be removed if considering the baseline mixed model. We assume the actual slab and sphere diffusion lengths lie in a known closed interval [a,b] with 0<a≤b. No local kinetics or further physical coupling is allowed. The objective is not to reconstruct unsupported geometry, but compute precisely **how much slab area remains compatible**.

**Results.** There are directly computable least and greatest compatible slab measures in the sense of nonnegative measure order, not merely sharp scalar bounds. If b<2a, the two geometry distributions are uniquely identified. In general let K*=floor(log2(b/a)). Among identical spectra with common geometry window, the maximum possible ambiguity in the slab fraction is exactly

    1 − 2^(-K*).

This bound applies to the slab/sphere portion after known cylinder subtraction (if normalized by total including cylinders, multiply by that portion's measured weight fraction). It is sharp even comparing a pure large-sphere population to an explicitly realizable finite mixed population.

## Componentwise reconstruction under the support prior

Write τ=2^k u with unique u∈[a,2a), k≥0 for τ≥a. Split the base interval into measurable strata on which K=K(u)=max{k≥0:2^k u≤b} is fixed, ignoring u>b. On a stratum pull all band measures back to its base coordinates. Denote the signed effective bands by η_k, sphere bands by p_k≥0 and slab bands by q_k≥0. Physical bands stop at K, and

    p_k=η_k+q_k−2q_(k−1),    q_(-1)=0,
    q_K=η_(K+1)/2.

The terminal equality is because η_(K+1) outside the physical window comes only from doubling q_K. All following claims assume that the given η is feasible in the model; a failure of positivity, unmodeled support or absence of compatible endpoints can instead flag a violation of the prior.

The least feasible q is computed from bottom to top by q_k^min=(2 q_(k−1)^min−η_k)_+ for k<K, with q_K fixed as above. Positive part denotes the positive variation of a signed measure, the least nonnegative measure dominating it. Every feasible q dominates these bands by induction, so the terminal constraint is still satisfied and the computed measure is feasible. Conversely the greatest feasible q is computed from top down by q_(k−1)^max=(η_k+q_k^max)/2 for k=K,...,1, with the same fixed q_K. Every feasible measure is bounded by this recursion; hence it is nonnegative and the bottom inequality p_0≥0 is also satisfied. All higher p_k vanish for this upper construction. The procedures are independent on finitely many strata and glue to global measures. Both slab masses are attained; every mass between them is attained by convex interpolation of the two spectra. If K*=0, q has only the terminal band determination, so there is no ambiguity.

At fixed support, these scalar mass endpoints are conditionally stable in TV error of **feasible effective measures**: the maximal endpoint map is 1-Lipschitz, since a perturbation in one band is propagated by successive halves and summed; the minimal map has Lipschitz constant ≤2^K*, by the contraction of signed positive-part in TV, forward factor two and the terminal half. This does not supply a TV error estimate from actual noisy impedance inversion.

## Universal worst-case bound and equality example

Compare two compatible decompositions ordered by slab mass, with sphere difference δp=p_large_slab−p_small_slab. Then ∫δp is minus the slab mass increase because total weighted area is η's mass. Also on each dyadic chain, ∑_k 2^(-k) δp_k=0 (end conditions and δp=δq−2D2δq). Let δp's positive and negative total masses be T+ and T−. Since the weight 2^(-k) lies in [2^(-K*),1], equality of weighted totals gives T+≥2^(-K*) T−. Also T− is at most the total sphere mass of the comparison specimen, hence at most the total weighted area A. Divide T−−T+ by A>0 to get the stated universal ambiguity.

For equality, start with unit sphere area measure δ_(2^K* a). It has no slabs. Iteratively use the exact linear relation to replace one unit sphere weight at 2r by half weight on a sphere of length r and half on a slab of length r. Iterating only the remaining sphere leaves sphere weight 2^(-K*) at a and slab weights 1/2,1/4,…,2^(-K*) on the respective smaller scales, all within [a,b]. This has slab fraction 1−2^(-K*) and identical entire linear transfer, area and volume. For common D one finite implementation starts with one sphere at radius 2^K* times the small radius and replaces its remaining sphere weight at each stage by two half-radius spheres per original sphere and the corresponding slab active area; lateral surfaces can be impermeable. Thus the dimensionless width threshold is substantive: if the active diffusion lengths are known to lie within a factor strictly less than 2, linear response in this ideal family can separate the two types, but at a wider window the ignorance can be large.

Run `python3 check.py | cmp - replay.txt`. Finite exact arrays reproduce extremizers and verify their identical effective measures through several dyadic depths.
