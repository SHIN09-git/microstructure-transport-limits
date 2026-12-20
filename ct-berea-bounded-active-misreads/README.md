# Fixed continuum bounds after a bounded number of erroneous phase reads

Author self-check and numerical replay, not instrument validation. This is a deterministic sensitivity analysis of the [active continuum certificate](../ct-berea-convex-guaranteed-active-reads/README.md). It allows any value of each unread phase and assumes only that at most e queried cell labels are wrong, with no independence or stochastic sensor model. It assumes exact cell registration and the same specified binary-phase uncertainty envelope and PDE.

## Safe interval for a report

Let U and R be the original upper conductance and upper resistance of fixed trial fields. The verified single-voxel decreases a_i (if low) and b_i (if high) are nonnegative and additive for the respective independent cell energies. For a reported low set L, discard the e largest a_i in L, or all if |L|≤e. For reported high set H, similarly discard the e largest b_i. Let the retained sums be a and b. All admissible true materials obey

```
1/(R-b) ≤ physical conductance ≤ U-a.
```

Each certificate endpoint is independently sharp for its fixed field over the possible true phase completions. For the maximum trial energy, the worst completion makes all other unknown cells high and reverses the largest eligible e low reports. For the maximum complementary energy, make all other unknown cells low and reverse the largest e high reports. These two extreme completions can differ. This is why up to 2e observations can be lost from the **interval**, despite the physical mistake count being only e for each completion. This does not assert extreme physical conductance itself is attained by either fixed field.

## Sharp worst-report reduction for fixed trial fields

Let S be the set of k reads and assume freely chosen phase labels within the uncertainty set. For T⊆S let F_T(z) be the exact-label width reduction for low/high configuration z on T, as defined in the previous package. The minimum robust width reduction over all possible reports on S is exactly

```
min_{T⊆S, |T|=max(0,k−2e)} min_{z∈{0,1}^T} F_T(z).
```

First, for a given report, replacing the optimal deletions of the e largest contributions on each side with arbitrary deletions of at most e per side cannot decrease the robust width reduction. The chosen optimal deletions retain at least max(0,k−2e) terms, and discarding additional terms can only decrease F. Conversely, pick T of the specified size and any assignment on T. Place the excluded sites into two groups, at most e in each, and report one group low and the other high. Deleting exactly those two groups is permitted by the two endpoint optimizations; optimal deletions can only lower the width reduction. Unrestricted reports are feasible because there is a possible material with all labels agreeing with the report, so this adversary does not rely on impossible noisy data. If k≤2e it can force no narrowing.

For any q≥1, take m_i(q)=min(a_i,q² b_i/R²). The convex tangent guarantees the sum of the smallest max(0,k−2e) of the selected m_i, minus (q−1)²/R; the guarantee can also be clipped at zero. At fixed q a batch of the k largest m_i maximizes this lower bound: every order statistic of its k weights is at least the corresponding statistic of any competitor. This says nothing about the true optimal policy with recomputed PDE fields or active error detection. An exhaustive synthetic script checks the identity for 700 small instances, including k≤2e and zero weights.

## Real image, simulated bounded-error reports

Same public PoreSpy central 64³ crop, outer-face electrodes, contrast 1000, 37,949 uncertain labels defined only by the chosen one-voxel dilation/erosion. Discrete q grid and chosen ranks use the same trial fields even after reading; bracket arithmetic is rational. Reports modeled as correct, or with at most e flips directed toward erasing large true-score contributions, are simulated from the documented source labels. The directed-flip columns are examples, **not** the worst possible reports or observed device error. Scores and query coordinates are determined before inspecting those labels.

| Reads | Error allowance | Guaranteed reduction (ppm) | Accurate report with same conservative allowance (ppm) | Example directed flips (ppm) |
|---:|---:|---:|---:|---:|
| 512 | 0 | 1341 | 29732 | 29732 |
| 512 | 4 | 1104 | 27160 | 24977 |
| 512 | 16 | 875 | 20680 | 14057 |
| 512 | 64 | 551 | 5627 | 647 |
| 2048 | 0 | 2411 | 66224 | 66224 |
| 2048 | 4 | 2173 | 59475 | 56514 |
| 2048 | 16 | 1943 | 51896 | 44425 |
| 2048 | 64 | 1618 | 33545 | 21043 |

The denominator is the original fixed-field interval width. A larger guaranteed reduction would require stronger evidence or recomputation, rather than merely assuming that misreads are rare. This is not a bound on how many scanner labels are wrong. In particular persistent, correlated, adaptive, or geometric position errors are covered only if they actually satisfy the supplied count and exact-cell assumptions.

Replay with the original [fixed PoreSpy fixture ZIP](https://github.com/PMEAL/porespy/blob/f07cc80dd57355080866bb3489896a3e05626ddc/test/fixtures/test_berea.zip). The code verifies both exact compressed and raw SHA-256; there is no image redistribution here.

```sh
sha256sum -c SHA256SUMS
python3 toy.py | cmp - toy-replay.txt
OPENBLAS_NUM_THREADS=1 python3 check.py test_berea.zip | cmp - replay.txt
```
