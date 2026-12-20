# Continuous PDE certificates and adaptive labels on the pinned Berea image

Author-side checked exact-inequality calculation on a measured image with a **hypothetical label envelope and conductivity contrast**; not laboratory conductivity validation, an independent review or a claim that the measured sample has these coefficients. The [original graph audit](../ct-transport-berea-audited-active-read/README.md) documents the fixed PoreSpy Berea ZIP, source issue, raw byte hash, origin limitations, and one-neighbor morphological uncertainty. This follow-up certifies a different model, the continuous scalar PDE on the piecewise-constant voxel coefficient field, with two equipotential *outer* faces and insulated lateral faces. We use analytic shape integrals and feasible fields; neither an assumed grid convergence rate nor a numerical solver residual is used as a continuum error bound.

## Transfer of finite fields into conforming continuum certificates

For a 64³ cube with unit voxel length and two faces at voltages 0,1, the conductance is min∫σ|∇u|² and the reciprocal of the minimum ∫|j|²/σ over unit-flux divergence-free fields; normalize by 1/64. Material label 0 is assigned unit conductivity and the other label 1/1000 as before. Convert a quantized graph potential to integer-scaled cube-corner voltages by averaging adjacent cell-center values (boundary padding is only a means of building a trial field), and set the two exterior faces exactly to their electrode values. Trilinear interpolation is H¹-conforming. The squared derivative is integrated by the exact tensor product of the unit-interval matrix (1/6)[[2,1],[1,2]] in the two transverse directions. This includes cross terms and is not the Jensen axial vertex energy.

For the complementary field, use the graph's exactly divergence-corrected face currents. Complete the missing two exterior face currents of each boundary voxel to balance its graph divergence, with all lateral exterior fluxes zero; the code then validates zero cell divergence and equal opposing net terminal current exactly. On each voxel, interpolate each vector component linearly only in its normal coordinate between the two face densities. These RT0 fields have continuous normal traces and exact zero divergence; no boundary potential is imposed on flux trials. Their complementary unit-flux energy is an exact sum of (F_-²+F_-F_++F_+²)/(3σ I²) over components and cells, from direct affine-square integration. Thus every reported interval encloses the exact continuous Dirichlet solution on the fixed voxel geometry. The standard [RT0 construction](https://mate.unipv.it/brezzi/papers/ecm0041.pdf) and [related fixed-geometry graph bracketing](../ct-two-staggered-graphs-continuum-bracket/README.md) provide context.

## Results and interpretation

| Mask | Continuous coefficient, rounded outward |
|---|---:|
| Eroded | [0.0699487,0.0989798] |
| Nominal | [0.1125506,0.1423931] |
| Dilated | [0.1541715,0.1987178] |

The continuum's certified nominal **lower bound** exceeds the earlier nominal graph's certified upper bound by over 2.28%. These two comparator models have different electrode placement (outer faces versus extreme voxel-center faces) as well as different field spaces, so this is a demonstrated difference between the stated problems, **not** isolated evidence of a universal discretization bias. The transferred trial fields are feasible but not necessarily nearly optimal. The continuous coefficient envelope remains monotone between the two extreme masks for any completion of unobserved labels.

## Active queries do not require the graph parity restriction

For the continuum energy, changing the label inside one voxel changes only that voxel's integrals for fixed trial fields. Interior boundary surfaces have zero volume; thus neighboring queried voxels require no overlap bookkeeping. For each uncertain voxel model the two possible readings:
* a low reveal reduces the upper trial energy by (1−1/1000)∫cell |∇u|²;
* a high reveal reduces the complementary trial resistance energy by (1000−1)∫cell |j|².

These reductions are additive for an arbitrary batch. Reuse the fields, invert the new resistance certificate, and evaluate the interval without solving another graph or PDE. The outcome-independent maximin score uses the minimum of upper energy reduction and the lower conductance improvement obtained from the linear reciprocal bound, as in the [graph rule](../ct-transport-active-bound-modularity/README.md); here there is no parity restriction because the material perturbations act on disjoint voxel interiors.

| Simulated exact reads | Guaranteed reduction, maximin | Realized maximin | Realized sum-score | Random subset median, 12 seeds/batches |
|---:|---:|---:|---:|---:|
| 512 | 0.1375% | 3.255% | 13.879% | 0.743% |
| 2,048 | 0.2209% | 10.983% | 25.224% | 3.101% |

The realized labels come from the original fixture only after ranking using extremal unknown masks and their fields. Twelve same-count random batches per budget are a small illustrative comparator, not a sampling confidence interval; their bounds are updated in exactly the same no-resolve manner. The sum-score rule is a heuristic as before. These values refer to the relatively wide **initial trial certificate** envelope; they need not remain the same with tighter optimized fields. The uncertainty set does not model real instrument classification or measurement error.

Run `OPENBLAS_NUM_THREADS=1 python3 check.py test_berea.zip | cmp - replay.txt` with NumPy/SciPy using the original [pinned source ZIP](https://github.com/PMEAL/porespy/blob/f07cc80dd57355080866bb3489896a3e05626ddc/test/fixtures/test_berea.zip). It checks exact source and raw SHA-256. No source image is copied into this research repository.
