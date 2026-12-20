# Convex guaranteed-width scores for exact label reads

Author self-check; not an independent validation or an instrument test. Readout experiments use the real public PoreSpy Berea voxel image, but the morphological uncertainty envelope, contrast and exact-read oracle are synthetic. The numerical result is intentionally mixed: preserving the nonlinear reciprocal gives a much better minimax bound on a toy instance, but makes only a few parts per million of difference on the specific CT crop.

## Certificate and exact relaxation

Fix the continuum primal and complementary trial fields of the [previous model](../ct-berea-optimized-continuum-bracket/README.md). Their initial upper conductance and upper resistance certificates are U and R. For one read site i, seeing low phase lowers U by a_i≥0, while seeing high phase lowers R by b_i≥0. Because the unknown cell interiors are disjoint, these are exactly additive for the fixed trial fields. The selected set S must have R−sum_S b_i>0; this is automatic here since even an all-high completion has a positive resistance energy. A high-indicator vector y gives exact immediate width reduction

```
F_S(y) = sum_i a_i (1−y_i) + φ(sum_i b_i y_i)
φ(s) = 1/(R−s) − 1/R.
```

This is reduction of the **certificate width**, not reduction of error in a point prediction. The worst binary value dominates its continuous relaxation, min over 0≤y_i≤1. Write λ≥R^−2 and use the tangent inequality, equivalent to 1/t+λt≥2√λ for t=R−s:

```
G_S(λ) = sum_i min(a_i, λ b_i) − (λR − 2√λ + 1/R) ≤ F_S(y).
```

The old linear guarantee is λ=R^−2. The exact continuous relaxation equals max_λ G_S(λ): at the minimizer in the compact box, let s* be the achieved saved resistance and λ=φ′(s*). Its stationarity inequalities separately put y_i=0 when a_i<λb_i, y_i=1 when a_i>λb_i, and allow ties; the affine tangent at s* has the same value as the convex objective and minimizes separately at those same coordinates. Conversely every tangent is a lower bound. This also treats b_i=0: then y_i=1 is optimal if a_i>0.

At a fixed saved resistance s, maximizing sum_i a_i y_i is fractional knapsack, sorting b_i>0 by descending a_i/b_i, with b_i=0 treated first. To prove the ordering, transfer a small fixed amount of resistance from a lower ratio site to an unsaturated higher ratio site; the reward does not decrease. Thus a relaxation minimizer can be taken as a threshold with at most one fractional site. For a binary upper bound on the adversarial minimum, evaluate all full prefixes including zero and full set, and take their minimum. In particular if the only fractional site j is strictly interior, along that segment F′ vanishes there and F′′≤2 b_j²/(R−B_end)³. Rounding to the nearer endpoint bounds the relaxation gap by b_j²/[4(R−B_end)³] via Taylor, where B_end is the larger cumulative resistance on that segment. If the relaxed optimum is itself a prefix, the gap is zero. The threshold certificate is an upper bound on the *worst* case, not an upper bound on every realized improvement.

For k sites, maximizing over sets and λ can be interchanged. At each λ take the k largest min(a_i,λb_i); optimizing that one-dimensional value maximizes the **relaxed certificate**, not necessarily the original binary or adaptive minimax. The value is piecewise affine minus a common strictly convex penalty in λ. In principle enumerate the positive crossings a_i/b_j and within each resulting interval check endpoints and the derivative-zero point. There is no need to search above (R−B_k)^−2, where B_k is the sum of the k largest b_i, since all piecewise affine slopes are at most B_k there. The checker uses a small rational grid q in [1,1.15] with λ=q²/R², selects candidates in floating point, and certifies the chosen batch and q exactly with rational energies. It does not claim to optimize the continuous search on the real fixture. The exact formula for the subtracted term with this parameter is (q−1)²/R.

Toy: U irrelevant, R=1, two sites with a_i=2/5, b_i=1/5. Linear guarantee 2/5; q=3/2 yields 11/20; exact adversarial binary minimum 13/20 (one high, one low). The exact relaxed minimum is 2√2−11/5, from the kink λ=2. The toy checker also exhausts subsets and binary outcomes for 360 exact small cases.

## One fixed true-geometry replay

Uses the central 64³ crop, exterior-face electrodes, contrast 1000, 37,949 uncertain cells, and the original one-voxel envelope; the dilated primal trial is optimized Q1 and eroded dual trial comes from the half-cell network, as in the optimized package. No further solver call is made after revealing any batch. Percentages are relative to the initial fixed-trial interval and are printed here in ppm. Rows enumerate the geometric labels as held-out outcomes *after* selecting the batches; they are not data-splitting claims across samples. The random comparator repeats 12 same-count batches of reads, not a generalizable confidence interval.

| Reads | Linear guarantee, rounded down | Improved guarantee, rounded down | Worst outcome upper bound for the chosen improved batch, rounded up | Chosen batch actual | Sum-score actual | Random median actual |
|---:|---:|---:|---:|---:|---:|---:|
| 512 | 1,339 | 1,341 | 1,342 | 29,732 | 86,446 | 5,388 |
| 2,048 | 2,404 | 2,411 | 2,412 | 66,224 | 176,569 | 23,022 |

On this crop the nonlinear correction barely changes the worst-case guarantee. Crucially the small guarantee is not just sloppy analysis: for the actual chosen batches, a threshold adversarial completion lies within one reported ppm unit of the lower floor (up to the two opposing rounding directions). This is a bound on immediate fixed-field narrowing under unconstrained free labels and does not bound what field re-optimization or additional structural evidence might accomplish. The sum-score heuristic works better for these particular realized labels but is not a worst-case ranking. Relative noise, correlated errors and imperfect registration are not covered.

## Replay

Obtain the original [pinned PoreSpy ZIP](https://github.com/PMEAL/porespy/blob/f07cc80dd57355080866bb3489896a3e05626ddc/test/fixtures/test_berea.zip); no image is copied here. The exact ZIP and extracted pixel bytes are verified. Use Python with NumPy/SciPy for the image; the synthetic check uses only the standard library:

```sh
sha256sum -c SHA256SUMS
python3 toy.py | cmp - toy-replay.txt
OPENBLAS_NUM_THREADS=1 python3 check.py test_berea.zip | cmp - replay.txt
```
