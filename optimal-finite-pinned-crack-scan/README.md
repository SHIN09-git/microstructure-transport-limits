# Optimal finite pin scans, with exact hidden cells for adaptive policies

Research note, author checked, not peer reviewed. Same registered one-dimensional pinned AT2 surface-term model and fixed Hölder coefficient class as the [complete-scan stability theorem](../holder-noisy-pinned-crack-inverse/README.md). It concerns ideal pinned energies at prescribed positions, not an apparatus or a coupled fracture test.

For n≥2 and worst-case absolute noise at most δ per reading, the best worst-case error in either L∞ or L¹ has order
```
n^(−β) + δ^(β/(β+2)).
```
A fixed equally spaced physical grid attains the upper bound. The lower bound permits arbitrary **deterministic adaptive** query positions and covers exact readings (δ=0). It does not assert a randomized lower bound. Constants depend on fixed λ and the nondegenerate coefficient prior; the estimator is information-theoretic feasibility, not a complexity claim.

## 1. Upper bound with hats tied to the observed positions

Use two candidates fitting the same grid values within δ. As in the complete-scan note write R=a_1/a_2, l=log E_1−log E_2, and y with dy/dx=1/a_1; in analysis the coordinate is allowed to depend on the candidate. The **observation grid itself remains the prescribed physical grid**. In y the transformed grid is quasi-uniform, and the exact difference equation is
```
−λ l_yy = (2/λ)(R² E_2²−E_1²) + R d_2 l_y − (λ/2) l_y² − d_2 R_y .
```
Both d_2 and E_i are uniformly Lipschitz and R,l_y are uniformly β-Hölder, as before. At every transformed observed node |l|≤Cδ.

Choose r comparable to max{1/n,δ^(1/(β+2))}. For small r take a subgrid of the observed nodes with all interval lengths between c r and C r in the y coordinate (take every appropriate integer number of physical grid intervals and merge the last one if short). For the finitely coarse case use the prior diameter. Differences between readings across an interval of this subgrid, together with the uniform Hölder modulus of l_y, give
```
∥l_y∥∞≤C(δ/r+r^β),   ∥l∥∞≤C(δ+r^(1+β)).
```
For the first, compare each derivative with the interval secant; the second follows by integrating over an adjacent subgrid interval. Use periodic indices when an interval straddles the chosen origin.

Select a subgrid interval whose **average of R** is maximal; fix any point y_c in it. Use the normalized, nonnegative, piecewise linear hat at its right endpoint if d_2(y_c)≥0, at its left endpoint otherwise. The hat vanishes at the two adjacent subgrid nodes. On its support R is within C r^β of its global maximum (the interval containing a maximizer already has average that close, and the hat sees only the selected interval and its neighbor). Its second derivative is a three-point signed measure supported **entirely on observed nodes** with total variation O(r^(−2)); thus the l_yy term is tested with error at most Cδ/r², not by interpolating an entire unobserved curve. Integration by parts gives `∫ R_y hat` proportional to (right interval average−left interval average). With the stipulated hat, the term `−d_2(y_c)∫R_y hat` is nonnegative.

Subtract d_2(y_c) from the remaining drift and then subtract any nearby constant from R when integrating by parts. Since d_2 is Lipschitz, the L¹ norm of the derivative of its difference times the hat is uniformly bounded: the difference is O(r), the hat has mass one and ∥hat'∥_1=O(1/r). This remainder costs O(r^β). The positive source term bounds below c(max R−1)−C(r^β+∥l∥∞) when max R≥1. The other terms are bounded by C∥l_y∥∞+C∥l_y∥∞². Therefore
```
max R−1 ≤ C(r^β+δ/r²).
```
Exchange candidates for the other ratio. The chosen r gives the stated upper bound. As in the continuum result, any feasible coefficient can be chosen as estimator; the true one is feasible. Products with the tent are legitimate by integration against continuous l and R and the piecewise linear distribution identity.

## 2. Exact lower bound: reflect unvisited cells without changing transfer

Fix a smooth periodic shape without a reflection center, for example q(x)=cos(2πx)+(1/4)sin(4πx). The first harmonic would force any proposed reflection center to be an integer or half-integer, for which the second harmonic has a nonzero odd part. Thus the L¹ distance between q(s+·) and q(s−·) on a period is strictly positive uniformly over shifts s, by continuity and compactness. Sup-norm separation follows as well.

Partition the physical circle into N=2n equal cells. For a small fixed η>0 choose the base periodic coefficient `a_0+η N^(−β) q(Nx+s_*)` for an interior a_0 of the prior bounds. Choose the shift s_* so that each cell starts at a stationary pin for that same microperiodic coefficient; a continuous differentiable periodic pin-energy curve has such a position. The corresponding one-cell monodromy P then has P11=P22. Indeed d=z_L−z_R equals (P22−P11)/P12 by the two eigenvector ratios in the first note, and E'=−dE/(λa) vanishes at the chosen phase.

Reverse the material order in any complete cell. Its transfer changes to J P^(-1) J for J=diag(1,−1): reverse the propagation coordinate and flip the signed flux. For det P=1 this exchanges only the diagonal entries, so at this chosen pin the reversed cell has **exactly the same transfer matrix**. Such reversal matches the phase value at each adjoining cell boundary, because the endpoints of the reference microprofile agree. The piecewise mixed coefficient has a uniform Hölder seminorm: each cell has the scaled Hölder bound, crossing one nearby boundary adds two such increments, and distances ≥1/N are covered by the full amplitude bound. Choose η so both the reference and all patterns of reflections are within the prescribed prior.

Run the deterministic adaptive policy on the reference coefficient using its exact readings. Reflect all cells with no queried point in their interiors. There are at least n such cells; a query exactly on a boundary does not constrain either neighboring interior. At any queried point the one-period monodromy is unchanged: the pieces of its own unmodified cell (if an interior point) are untouched and every fully traversed changed cell has identical transfer. A boundary start traverses only complete cells. Thus every queried E value is identical, and induction gives the same adaptive transcript on the reflected coefficient. But their L¹ difference is at least a fixed multiple of N^(−β), since at least half the cells are changed and the shifts have the uniform nonsymmetry gap. The same bound holds in L∞. This is an exact noiseless lower bound for a finite policy, not just near equality hidden by noise.

The complete-scan two-point lower bound supplies the independent δ^(β/(β+2)) error even if all positions could be read; it continues to hold for finite policies. The maximum of the two lower orders bounds their sum up to a factor two, as required.

## Replay

Run `python3 check.py | cmp - replay.txt`. The replay checks the exact transfer reversal identity on rational matrices, and the finite-element hat slope/point-measure identities on an irregular transformed grid. The argument does not imply that a real crack can be pinned and sampled this accurately, and it makes no claim about randomized querying.
