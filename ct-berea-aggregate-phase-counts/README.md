# What a registered aggregate phase count actually certifies

Author self-check, not external review or physical measurement. Start from the same 64³ Berea CT model and conforming trials as [the fixed-field active label certificate](../ct-berea-convex-guaranteed-active-reads/README.md). The binary PoreSpy image is real; the envelope, geometry registration, hypothetical count oracle and conductivity contrast are model choices. This note asks what correctly aligned **counts** can verify, not how to acquire such counts in a lab.

## Exact fixed-field certificate from group counts

Write U for the primal upper conductance, R for the complementary upper resistance. Each unknown cell has a_i≥0 (drop in U if established low phase), b_i≥0 (drop in R if established high phase). Therefore disjoint group readings need not identify positions individually. In a registered group G of size n suppose phase membership is unknown but its high count lies in [m_-,m_+]. At least n−m_+ are low and at least m_- are high. Thus the smallest possible upper-side gain is the sum of the n−m_+ smallest a_i in G; the smallest dual-side gain is the sum of the m_- smallest b_i. Both are independently attained by permissible assignments within the count range. They may be attained by different material completions. Adding these gains A and B across disjoint groups gives the certified interval [1/(R−B), U−A]. Unobserved groups give zero guaranteed gains. These are exact extremal values of the *fixed trial expressions*, not of the effective coefficient itself. A measured total count in a spatial block can serve as an uncertain-cell count if the count of all unambiguous high cells in that same registered block is known and subtracted without additional error.

Refining a partition with exact compatible counts can only tighten this interval: the feasible phase masks strictly shrink or remain the same. With separately noisy counts, refinements need not be comparable unless they imply the earlier bounds. Overlapping sets are not handled by simply adding their individual bounds.

An explicit comparison to reading every label in a group: at fixed m, the lost primal gain is at most min(m,n−m) times the range of a_i, and the lost complementary gain has the analogous bound for b_i. Exchange the difference between the realized subset and the sorted smallest subset; at most min(m,n−m) cells are exchanged, each costing at most the corresponding score span. Then converting a lost complementary gain ε to a loss in lower conductance gives exactly ε divided by the product of the two remaining resistance certificates, and at most ε/(R−sum_all b_i)². Thus groups whose two sensitivity weights are nearly constant preserve nearly all certificate value of individual reads; groups of unrelated similar scores may not be physically measurable together.

## Fixed true-geometry demonstration

The count locations/partitions depend only on the prescribed coordinates or on trial sensitivities, never on the nominal true labels that produce the hypothetical counts. All comparisons use unchanged fields and the original certificate interval as denominator. All labels outside the one-voxel band agree by construction. Some outputs (ppm rounded down):

| Hypothetical aggregate | Nonempty groups | Exact supplied counts: width reduction | Supplied count ±1 independently in each group |
|---|---:|---:|---:|
| One overall count | 1 | 42,657 ppm | 42,649 ppm |
| Axis-0 slabs 8 voxels thick | 8 | 47,987 ppm | 47,913 ppm |
| Axis-2 slabs 8 voxels thick | 8 | 86,669 ppm | 86,589 ppm |
| Cube tiles of side 16 | 64 | 127,716 ppm | 126,735 ppm |
| Nonspatial field-score groups | 64 | 284,819 ppm | 283,671 ppm |
| Nonspatial field-score groups | 1,024 | 364,854 ppm | 344,208 ppm |
| Nonspatial field-score groups | 16,384 | 411,149 ppm | 152,690 ppm |

Axis 0 is the loaded direction; improvement differs materially across orientation on this crop. The nonspatial benchmark groups rank first by a_i and then by b_i within blocks of the first rank; they are conceptual upper-detail use cases, not a claim that a scanner can supply those aggregate counts. The many small groups become far less informative under ±1 count uncertainty. Exact registered count queries returning one integer from many cells and individual point reads are different oracles; comparing their counts numerically does not compare acquisition cost. These are conductivity model certificates, not measured porosity, scanned phase classification accuracy, or hydraulic permeability.

The known range in segmentations of original digital-rock benchmarks motivates calibrated aggregate readouts ([Andrä et al., benchmark Part I](https://doi.org/10.1016/j.cageo.2012.09.005); [Saxena et al., numerical sensitivity to voxel size and segmentation](https://www.sciencedirect.com/science/article/pii/S0264817217302593)). This replay does **not** use those separate expert segmentations or their measured physical properties. No journal-level, novelty, or validation claim is made.

## Replay

Original [fixed PoreSpy fixture ZIP](https://github.com/PMEAL/porespy/blob/f07cc80dd57355080866bb3489896a3e05626ddc/test/fixtures/test_berea.zip), NumPy and SciPy. Exact original ZIP and raw hashes are checked and no image is redistributed. The toy script exhaustively checks 180 small instances of the endpoint or score-span statements.

```sh
sha256sum -c SHA256SUMS
python3 toy.py | cmp - toy-replay.txt
OPENBLAS_NUM_THREADS=1 python3 check.py test_berea.zip | cmp - replay.txt
```
