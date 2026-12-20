# Optimal recovery of the layered weight distribution from ideal limiting slopes

Research note, author checked; no peer review, priority, apparatus, or experimental claim. The [layered crossover theorem](../layered-interface-angular-crossover/README.md) identifies an exact limiting derivative at exponentially small angles, not a direct readout at any fixed exponent. This note asks what information that *ideal* limit contains. Finite-exponent bias is not bounded here.

Normalize the law of the squared layered weight to a probability μ on [0,1] by the known affine map from [m²,M²], with 0<m<M. Scaling the observed limiting derivative by its known smooth factor and rescaling the independent variable give
```
G_μ(y)= ∫ sqrt((z−y)_+) dμ(z),    0≤y≤1.
```
Constants below are absolute for this normalized law; in physical units they acquire the known endpoint factors. We recover the distribution, not the ordering of layers. For 0<δ≤1 and n≥2, the best worst-case W_1 error for n point readings of G with arbitrary deterministic error in [−δ,δ] has order
```
n^(−1) + δ^(2/3).
```
The upper bound uses a fixed grid. Both lower bounds allow deterministic adaptive locations and arbitrary estimators. No randomized lower bound or real noise law is asserted. The continuum inverse also has a sharp δ^(2/3) modulus. The lower-bound families have densities bounded above and below and hence can be realized by bounded periodic layered coefficients via quantiles (no smooth periodic-coefficient class asserted here).

## 1. A deterministic L¹ stability lemma

Let ν be another candidate and write F(x)=μ((x,1])−ν((x,1]), extended by zero off [0,1] as an almost-everywhere function. Then W_1(μ,ν)=∫|F|, the standard one-dimensional transport identity, and the total variation of F on the line is at most 2. In particular ∥F(·+u)−F∥_1≤2|u|, including atoms at the endpoints; this follows directly by writing the differences as integrals of indicators of intervals between x and x+u and applying Tonelli against μ+ν.

Write G=G_μ−G_ν, and A G(x)=∫_x^∞ G(y)/sqrt(y−x) dy for x∈[0,1], setting G=0 for y>1. The beta identity (apply Tonelli separately to both probabilities) shows (2/π) A G(x)=∫_x^∞ F(z)dz. Set both A G and F equal to zero to the right of 1. Thus the forward-length-h average of F is (2/(π h))(A G(x)−A G(x+h)). The kernel of this difference in s=y−x is
```
k_h(s)= 1_{s>0}/sqrt(s) − 1_{s>h}/sqrt(s−h).
```
It has L¹ norm 4√h: its positive integral up to h is 2√h; the difference on (h,∞) is negative and direct integration gives the same absolute integral. Extend G by zero on the left of zero for convolution estimates, which does not alter evaluations x≥0. Fubini gives on [0,1] an L¹ bound (8/π)∥G∥_1/√h on the average of F. Its distance to F is at most h by integrating the translation estimate. Choosing h=min(1,∥G∥_1^(2/3)) proves
```
W_1(μ,ν) ≤ C ∥G_μ−G_ν∥_(L¹[0,1])^(2/3).
```
If ∥G∥_1=0 pass with h→0. This classical Abel half-differentiation tradeoff is used in this specific ideal observation model.

## 2. Fixed-grid upper bound

Use the n equally spaced nodes including both endpoints and h=1/(n−1). For each z∈[0,1] the L¹ discrepancy between f_z(y)=sqrt((z−y)_+) and its linear grid interpolant is uniformly O(h^(3/2)). Indeed, cells meeting [z−h,z+h] number at most four and each has error integral O(h^(3/2)) by a direct supremum bound. Cells wholly beyond the cutoff have zero error; the remaining cells, to its left, with distance at least jh, have error integral at most (h³/8) sup|f_z''|≤C h^(3/2) j^(−3/2). Summing proves the estimate; integration against μ commutes with interpolation, and the absolute-error bound passes through the integral.

The interpolant G̃ of the noisy values therefore obeys ∥G̃−G_μ∥_1≤C h^(3/2)+δ (nonnegative linear interpolation weights sum to one). Choose a probability with G nearest to G̃ in L¹. The map from probabilities with the weak topology to L¹ is continuous by pointwise continuity and domination; compactness gives existence, with no computational-cost assertion. Triangle inequality and the lemma give error ≤C(h+δ^(2/3)).

## 3. Lower bound from continuum noise

Choose a fixed nonnegative smooth bump ψ compactly supported inside (0,1), equal to one on some interval. For h sufficiently small let F_h(x)=c h ψ(x)sin(x/h), with fixed c>0 small. It is the difference of the tails of two probabilities of densities 1∓F'_h/2, both bounded between 1/2 and 3/2 and with equal mass since F_h vanishes at both endpoints. Averaging |sin| on the interval where ψ=1 gives W_1≥c' h. Integrating the tails by parts in the forward kernel gives G=(1/2)∫_y^1 (z−y)^(−1/2) F_h(z)dz. The integral without the h factor is O(√h) uniformly in y: the region z−y≤h has that bound directly, and one integration by parts on the rest costs at most h times a boundary value O(h^(−1/2)), plus h times the integral of the envelope derivative O(h^(−1/2)+1). The envelope vanishes at the upper endpoint. Thus ∥G∥∞≤C h^(3/2). Choose h proportional to δ^(2/3); the midpoint of the two curves is a common transcript everywhere under the δ budget, so even adaptive points cannot distinguish the candidates. The triangle inequality proves the lower bound. Constants can be extended to δ up to one by decreasing the comparison constant.

## 4. Lower bound from a finite number of exact readings

Run any deterministic adaptive procedure on the uniform density and freeze its resulting at most n locations y_i. Take N=2n equally long disjoint intervals of length 1/N. On each put a translated and dilated nonzero smooth bump F_j(x)=N^(−1) φ(Nx−j) with fixed nonnegative φ compactly supported in (0,1). The coefficients c_j∈[−1,1] that annul all n linear measurements of F=∑ c_j F_j form a compact polytope containing zero, in the solution subspace. At any vertex at least N−n coordinates are at ±1: otherwise there is a nonzero null vector supported on the unsaturated coordinates and short movements both ways contradict extremality. The disjoint supports give ∫|F|≥(N−n)∫φ/N²≥c'/n. Normalize φ so sup|φ'|≤1; the densities 1∓F'/2 are valid and each yields exactly the uniform density's readings at all frozen sites. Induction on query number shows that both reproduce its entire adaptive transcript. Their W_1 separation gives the desired worst-case lower bound even with no noise. Taking the maximum of the two lower bounds is equivalent to their sum in order.

## Replay and scope

Run `python3 check.py | cmp - replay.txt`. The small analytic replay uses a single atom to verify the beta identity constant and computes exact-in-form L¹ interpolation error across increasingly fine grids (float tolerance). The rate above is proved for the entire probability class, not inferred from this replay. The underlying fractional identity is classical; see e.g. [Bergounioux et al. on Riemann–Liouville regularity](https://www.mdpi.com/2075-1680/11/1/30). This note claims the rate only for ideal angular crossover readings and does not certify how to measure the slope or achieve a given δ on an instrument. The lower bound does not preclude stronger rates for a smaller prior class.
