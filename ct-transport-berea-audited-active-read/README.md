# Real Berea-labelled image, synthetic uncertainty: certified targeted transport reads

Author-side checked computational case, **not a laboratory conductivity result**. The geometry is the publicly distributed [Berea 200³ binary PoreSpy test fixture at its fixed revision](https://github.com/PMEAL/porespy/blob/f07cc80dd57355080866bb3489896a3e05626ddc/test/fixtures/test_berea.zip), named and described as a Berea crop in the [upstream issue](https://github.com/PMEAL/porespy/issues/326). [PoreSpy reference](https://doi.org/10.21105/joss.01296); segmentation sensitivity is established, e.g. [this digital-rock study](https://doi.org/10.1016/j.marpetgeo.2017.07.004). The archive is used as an immutable image fixture, not as evidence of a registered grayscale threshold, rock orientation, or matched instrument conductivity. No images are re-distributed here.

## Model and byte provenance

Archive SHA-256 `b6d0a6532b864ea3810d67d42c3319401b8e010548ae501fef955d69cb047775`, upstream blob `1657044a661dcc006cb6dd94fea8ac1f216def89`. The exact ZIP entry `Berea_center_cropped_200_200.raw` is 8,000,000 bytes, SHA-256 `41645ebcec5de09a6ba0b094af29a9123e9e50edd4b874a0c5ebc381c70c49a9`, and is loaded as uint8 in C-ordered 200³. It contains 1,592,109 zero-labelled and 6,407,891 255-labelled voxels. Our declared assignment makes label 0 high-conducting, conductivity 1 vs 0.001 on its complement. We do not claim the contrast is that of this physical sandstone. Axis order here is just Python array order; it is not registered to a physical specimen direction.

Take the centered 64³ crop. To simulate binary segmentation uncertainty, erode and dilate the **full** label-0 mask by one six-neighbor voxel before cropping. Admissible labels are arbitrary between those two masks. There are 56,511 eroded high, 74,784 nominal high and 94,460 dilated high voxels; 37,949 sites are uncertain (about 14.5% of this crop). This is a deterministic hypothesis about vulnerable labels, not an experimentally measured uncertainty band. The graph is nearest-neighbor with harmonic face averages of the two phase conductivities, two flat equipotential faces on the requested array axis and insulating outer sides. Multiply unit-voltage graph conductance by (L−1)/L² for the cube's normalized coefficient. This is a finite **discrete resistor** result, not a continuum discretization error bound.

## Exact primal–dual enclosures on the actual image

For axis 0 the normalized certified brackets (rounded outward) are:

| Mask | Coefficient interval |
|---|---:|
| Eroded | [0.0675026, 0.0675027] |
| Original | [0.1100322, 0.1100323] |
| Dilated | [0.1514544, 0.1514545] |

The uncertainty interval is about 0.0839518 wide (upper to lower ratio >2.24); the original normalized value is not an outer bound. Both morphological extremes and the original have a high-label component spanning axis 0. In the nominal case the spanning component has 73,186 voxels; connectivity alone does not diagnose the large width. Simple bounds from axial series-of-plane-sums and independent straight columns on the original sample are about [0.00161516,0.25182969], an enclosing interval over 150-fold by endpoint ratio. Those summary quantities may need substantial image access; this is not a comparison of measurement acquisition costs.

The solver first generates floating voltages, then rounds to rational potentials at denominator 10⁸. Those feasible potentials give exact upper energy. Integer conductances have common denominator 1,001,000 (for contrast 1000). Compute integer edge currents and correct each axial column by a cumulative interior divergence routed to the far electrode; the graph verifier checks exact zero interior divergence and exact equality of total source and sink currents. Normalize this corrected flux to unit net current and compute its resistance with exact rational reductions to give the lower bound. The script does not use the reported iterative tolerance as a proof. Optional full mode also checks nominal axis enclosures for a 96³ central crop.

## Sparse reads on the same real geometry

Use only one parity of uncertain voxels, 18,995 candidates, and select labels without using the nominal truth at ranking time. The [exact trial reuse rule](../ct-transport-active-bound-modularity/README.md) gives a one-shot new interval from those labels without a new PDE solve. The realized labels are taken from the existing fixture, not from a physical probe. The table summarizes axis-0 narrowing relative to the initial certificate width:

| Number of labels | maximin-score placement, immediate | sum-score placement, immediate | uniform random parity subset median, 12 batches |
|---:|---:|---:|---:|
| 512 | 2.86% | 8.01% | 0.92% |
| 2,048 | 8.13% | 17.03% | 3.41% |

The maximin columns have outcome-independent guaranteed width improvements of about 0.109% and 0.187%, computed exactly before reading the labels (the much larger reductions listed in the table depend on what was found); above percentages are the **realized** reduction, not that guarantee. The sum rule is a heuristic; here the upper-only score gives almost identical realized narrowing. For the 2,048 sum-score labels, resolving the two updated extremal graphs instead of reusing the old fields narrows the interval by >32.07%; random subsets in the table were **not** separately resolved, so the 32.07% must not be compared as an equal-computation random improvement. This single volume and its hypothetical uncertainty mask do not establish that either selection strategy is universally useful.

## Replay

Download the original ZIP yourself from the pinned PoreSpy fixture. Run `OPENBLAS_NUM_THREADS=1 python3 check.py test_berea.zip | cmp - replay.txt` with NumPy and SciPy (CG with rtol, atol). The script first verifies both exact input hashes. With `--full` after the file argument it also performs the additional nominal-axis and resolved-extrema calculations; the default replay is the quicker pinned axis-0 check. These certificates are for the explicit graph model only, with no experimental prediction or peer-review claim.
