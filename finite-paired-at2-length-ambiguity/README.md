# Exact finite-point ambiguity in paired AT2 length calibration

Research note, author checked, not peer reviewed. Both oriented half-impedances are available, so this information is equivalent to the pair of [oriented and total full curves](../paired-at2-calibration-sharp-noise/README.md). Full exact scans determine λ on every nonconstant case. In contrast, **any fixed finite number of exact point queries**, even deterministic adaptive ones, fail to identify λ in a near-homogeneous class. The ambiguous models can have a nonconstant baseline and satisfy a strict local nondegeneracy margin. The perturbation size for this exact finite-data result may depend on the query locations; no minimax n-rate lower is asserted.

## 1. At a near-homogeneous profile, any finite vector of readings is locally onto

Fix a smooth positive periodic a, with m≤a≤M, and a fixed interior length λ. Suppose
```
λ ∥a'∥∞ < 2 m²/M.
```
Choose global positive solutions u_L,u_R of the two half-line problems, continued periodically by their Floquet multipliers and normalized at any reference point (the exact normalization is immaterial). Then u_L(x+1)=t u_L(x), u_R(x+1)=t^(-1)u_R(x) for t>1. Also λa u_L'/u_L lies in [m,M], and −λa u_R'/u_R lies there. For a smooth periodic variation w in the coefficient, differentiating each minimizing half-energy at pin x gives
```
D_a z_L(x)[w] = (λ u_L(x)^2)^(-1) ∫_(−∞)^x V_L(y)w(y)dy,
D_a z_R(x)[w] = (λ u_R(x)^2)^(-1) ∫_x^∞ V_R(y)w(y)dy,
V_L=u_L²+λ² u_L'^2,   V_R=u_R²+λ² u_R'^2.
```
The derivative by the envelope identity is justified by smooth dependence of the growing and decaying eigendirections of the positive period matrix, and exponential tails uniformly in a small neighborhood.

For each open arc between consecutive distinct pins, use one lifted period. On this arc the kernels from all left queries are constant multiples of V_L and from all right queries constant multiples of V_R, by summing a geometric series over translated half-lines. The respective prefactors for the query at x_i jump by a nonzero amount at x_i, and are constant elsewhere on the lifted period. In particular the jumps do not cancel among different queries of the same orientation at distinct pins. To see the jump concretely, the unfolded kernel contributes at y=x_i from its own period just on one side; all other translates stay on the same side and have continuous prefactors there. One may take the period cut away from all pins, so every pin is an interior jump of the representation.

The two V's are linearly independent on every open arc. Direct differentiation gives
```
V'=4u u'−2λ²(a'/a)u'^2
```
using u''=u/λ²−(a'/a)u'. The assumed bound gives `|λ² a' u'/(a u)|≤λ∥a'∥∞ M/m²<2`. Hence V_L is strictly increasing and V_R strictly decreasing, both positive. If a linear combination of all reading kernels vanishes as a functional on smooth periodic w, it vanishes on each open arc, so the independent V_L,V_R force both prefactors to be zero there. Taking their separately zero jumps at each pin proves all the coefficients vanish. Thus the coefficient differential of the 2n-dimensional data map onto readings of both signs at n distinct pins is surjective. Basic finite-dimensional linear algebra furnishes 2n smooth periodic coefficient directions with invertible data Jacobian, for example by testing this distributional independence against smooth functions. Their size can depend on the chosen pins.

## 2. Exact data agreement with different λ

Fix a positive smooth nonconstant interior coefficient obeying the slope bound (an arbitrarily small nonconstant periodic mode suffices), and its interior λ. For any fixed finite distinct pins, restrict the coefficient to the affine span of the selected directions. The half-impedance data are smooth functions of these finite parameters and λ by ordinary differential equations and the simple Floquet eigenvectors. The implicit function theorem yields nearby coefficients for all nearby lengths that give those exact same 2n values. For a sufficiently small length change the coefficients remain positive, within prescribed prior bounds around the chosen interior model, nonconstant, and preserve any strictly satisfied local margin by continuity of the full paired curves.

For a deterministic adaptive finite-budget procedure, run it on this base model with exact values to obtain its finite set of visited pins. Apply the preceding result to this set (deduplicate repeated pins and allow the procedure to ignore one of the two returned values when desired). Induction on the transcript gives the same next pin, same values and same output for the alternative nearby length. This is exact non-identification, not delayed revelation from a noisy instrument. The argument is not a lower bound with a prescribed uniform length separation and does not assert the same exact ambiguity for an arbitrary continuous distribution of randomized query locations.

## 3. A finite-grid guaranteed upper width

In the same nondegenerate class, n equally spaced paired readings with error bound δ guarantee feasible lengths within interval diameter at most
```
C [δ^(2β/(β+1))+ n^(−2β)].
```
Indeed two feasible curves differ by at most Cδ at the observed nodes in g=log E and d, and each difference is uniformly C^{1,β}. Linear interpolation of the *difference* on each known physical interval has sup error O(n^(-(1+β))), by comparing its derivative with its secant and using the uniform derivative modulus. Hence the noiseless full-curve norm discrepancy is at most C[δ+n^(-(1+β))]. Invoke the full-curve stability theorem, including its fixed common margin, and use exponent 2β/(β+1)≤1. This proves an upper width only. The exact finite-point ambiguity above does not prove that the n^(-2β) term is sharp. Indeed, at δ=0 and with a publicly supplied nondegenerate interval, two paired observations at arbitrarily close locations in that interval give both derivatives to uniformly O(h^β) by secants, where h is their separation. The pointwise expression in §1 of the full-curve note then estimates λ to O(h^β). With no minimum admissible spacing, the infimum of the worst-case error over two-pin designs is **zero**, even though no individual finite deterministic design is exactly identifying. This is why the uniformly spaced upper width and the exact-data non-identification are not a claimed positive finite-query minimax rate.

## Replay

Run `python3 check.py | cmp - replay.txt`. The script checks the rational monotonicity margin and checks a two-point determinant for positive counter-monotone arc basis functions; no numerical inverse or laboratory data enter the proof.
