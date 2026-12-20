# Logarithmic noise barrier for speed-conditioned orientation recovery

Author-checked minimax result for ideal limiting sweeps in the [critical elastic interface](https://github.com/SHIN09-git/microstructure-transport-limits/blob/0141b191c7babcaa215d439d6fe72696d149d560/short-bridge-critical-elasticity/README.md). It separates the [exact two-fold reconstruction](https://github.com/SHIN09-git/microstructure-transport-limits/blob/be2e693064f8b28da6129c1e5da047912ba46215/elastic-two-sweep-unfolding/README.md) from inference under imperfect measurements. The Stieltjes transform and polynomial approximation are classical tools (see [NIST DLMF §1.14](https://dlmf.nist.gov/1.14)); the lower alternatives here are actual smooth beam profiles with many exact geometric matches, not arbitrary signed abstract sources.

## Observation model and conclusion

Let X=1/s be the axial tangent cosine, t the unit tangent, C=β0 E_Y fixed, and ν(E)=∫_{X∈E} C X ttᵀ dz the speed-conditioned quadratic tangent measure. We observe the **limiting** spring matrices K_j(τ) with deterministic sup-norm error ε, throughout a fixed compact interval of positive τ and over any fixed compact set of passive isotropic matrices M_j strictly bounded and coercive. Give the observer all limiting scalar electrical leakage sweeps as well. The recovered quantity is ν in bounded-Lipschitz distance, tested entrywise or with equivalent matrix norms. In this model the worst-case error is at least c/log(1/ε) for small ε, even with all mechanical sweeps in the specified compact design box. No uniform total-variation consistency is possible. If the design includes one known injective setting γ<1/3 from the two-fold paper, an O(1/log(1/ε)) conditional upper bound holds under the same continuum observation model. The upper bound is not asserted for a generic pair of ordinary folded settings, and neither claim is a number of samples, a finite-cell resolution guarantee, or an experimental likelihood model.

## Realizable lower alternatives

Fix an interior cosine interval [a,b]⊂(0,1). At k+1 equispaced values x_i=a+i(b−a)/k define

    c_i = (-1)^i binom(k,i)/2^k .

These weights have absolute sum one and annihilate every polynomial in x of degree less than k. At each value use four smooth paired ± slope plateaus with the same fixed ramps, as in the [folded-width construction](https://github.com/SHIN09-git/microstructure-transport-limits/blob/be2e693064f8b28da6129c1e5da047912ba46215/elastic-two-sweep-unfolding/README.md). Choose the unequal plateau widths by the signed change δ_i=λ x_i c_i, with base widths at least 2|δ_i| and constant λ small. The sum of positive widths is bounded independently of k; the fixed ramps for each finite k can be chosen to fit within the remaining length, with common substantial vertical end collars. In both specimens each signed pair returns the horizontal position to zero; only the assignment of extra long versus short plateaus to x or y changes. The rungs remain smooth for each fixed k. In taking the PDE limit, fix such a profile first; its bend regularity is not uniform in k.

The two profiles have the same speed histogram and therefore the same limiting scalar electrical leakage family. They also match area, hard volume, and **all even area-normal tensors of order 2d<k**: the previous circle formula weights the orientation-polynomial difference by δ_i/x_i=λ c_i, and a normal moment of order 2d is a polynomial in x_i² of degree at most d after sign pairing. Ramps and end geometry contribute identically. The actual difference in speed-conditioned quadratic tangent measure, on the other hand, is a fixed nonzero multiple of

    Σ_i c_i x_i²(1−x_i²) diag(1,-1,0) δ_(x_i).

Its total variation is bounded below independent of k because the interval is strictly interior. A Lipschitz sawtooth of consecutive heights ±(b−a)/(2k), with sign matched to c_i, has slope at most one and bounded absolute value at most one. This tests a bounded-Lipschitz difference at least c/k. These geometric profiles are not claims of exact equality of finite-cell electrical operators.

For each fixed passive choice the difference is read mechanically through the Stieltjes kernel (τ+r_j(X))^-1 in the inverse-spring formula, where r_j is the known cubic. The kernel extends holomorphically to a fixed complex neighborhood of [a,b] uniformly over the design box, since its real denominator is bounded positively and coefficients vary over a compact set. Hence the kernel multiplied by X²(1−X²) has a degree-(k−1) polynomial approximation on the interval with error O(ρ^-k) for some uniform ρ>1. Moment cancellation bounds the transform difference by that error, and the fixed positive τ interval gives uniform stability of conversion from the transforms to K_j. Thus all mechanical observations are at most Cρ^-k apart. Taking k comparable to log(1/ε), a common corrupted dataset can be compatible with both profiles. Their BL separation proves the lower bound, while their fixed TV separation precludes uniform TV consistency. The same argument applies to adaptive choice inside the allowed parameter box, since a uniformly indistinguishable pair was constructed.

## Logarithmic upper at an injective passive setting

Choose a fixed γ<1/3, so r(X) is strictly increasing with derivative bounded below on the full possible cosine interval, and its inverse is Lipschitz. Converting K errors to Stieltjes errors is Lipschitz on this compact positive τ range by uniform SPD. Scale the known compact r interval affinely to [-1,1], writing r=m+d y. For the pushed measure difference η, the observed transform (after the factor τ+m) is

    F(t)=∫(1+t y)^-1 dη(y),     t=d/(τ+m)∈I⊂(0,1).

The observation interval I is nondegenerate and bounded away from 0 and 1. F is uniformly bounded on |t|≤R for any chosen max(I)<R<1, since total variation is uniformly bounded. Its modulus on I is O(ε). Apply the two-constants theorem to log|F| in a disk of radius R slit along I (zeros only improve the subharmonic inequality). On a fixed circle |t|=r<min(I), the harmonic measure of the slit has a strictly positive minimum α, so |F|≤C ε^α there. Cauchy's estimates now give

    |∫ y^j dη(y)| ≤ C ε^α r^-j.

For any uniformly bounded 1-Lipschitz test on [-1,1], Jackson approximation gives a degree-n polynomial with uniform error C/n and uniformly bounded sup norm. Its monomial coefficient sum grows at most C 3^n, by Chebyshev expansion of a bounded polynomial and the recurrence for Chebyshev polynomials. Thus the tested measure difference is at most C/n+C ε^α(3/r)^n. Choose n a sufficiently small constant times log(1/ε), giving the upper bound. Pull back Lipschitz tests via r^-1 to get the same statement for the original ν. This applies to any two models consistent with the noisy continuum data, and supplies a minimax upper bound without claiming a numerically economical reconstruction algorithm. The logarithmic rate is sharp in this setup by the realizing alternatives above.

Replay verifies the alternating-binomial cancellation and the explicit sawtooth lower witness, not a PDE or instrument solver: python3 check.py | cmp - replay.txt.
