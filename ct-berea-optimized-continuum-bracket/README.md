# Tightening certified continuum conductivity on an unchanged voxel image

Author-side replay and self-check. This is a fixed-geometry numerical certificate, not independent review, a material permeability measurement, or evidence about scanner errors. It holds the mask, contrast, crop, electrode convention, and PDE fixed from the [previous continuum phase-read package](../ct-berea-continuum-certified-phase-reads/README.md). It only changes the trial fields.

## Compare the original and improved upper/lower certificates

| Mask | Earlier outward interval | Improved outward interval |
|---|---:|---:|
| Eroded | [0.0699487, 0.0989798] | [0.0700657, 0.0763583] |
| Nominal | [0.1125506, 0.1423931] | [0.1132194, 0.1185513] |
| Dilated | [0.1541715, 0.1987178] | [0.1542918, 0.1626658] |

The old and new trials apply to exactly the same axis-0 continuum coefficient. The certified nominal upper/lower ratio is less than 1.0472. The certified extremes are separated by a factor greater than 2.0206 (`0.1542918/0.0763583`); that is genuine model uncertainty if the two masks are both admissible, not finite element error. Conversely, [0.0700657, 0.1626658] safely contains **all** completions of this one-voxel envelope, by monotonicity. These distinctions hold independently of solver convergence for the underlying PDE; feasibility and outward rational calculations establish the intervals. Earlier gains from active phase reads concern different trial fields and are not transplanted to this narrower interval.

## Where the guarantees come from

The continuous unit-potential-difference problem uses the complete two outer axis-0 faces; other faces insulate. Cube size is one, electrode spacing is 64, cross-sectional area is 64 squared, and conductivity is therefore converted from conductance by dividing by 64. The phases have coefficients 1 and 1/1000.

The primal trial solves the graph representation of the conforming Q1 stiffness matrix. By the [cube identity](../ct-voxel-q1-diagonals-rt0-graph-preconditioner/README.md), each local face or body diagonal receives the cube coefficient divided by 12 and axial links have zero weight. Potentials are rounded on an integer lattice with exact electrode values. The explicit rational graph energy is the continuum energy of that field and an upper bound regardless of solver accuracy.

For the two extreme masks, an auxiliary center graph uses half-cell boundary edges to seed an RT0 field. For the nominal mask, instead use the true RT0 mass: each opposing-face pair has diagonal weight 1/(3 times the local conductivity) and off-diagonal weight 1/(6 times the local conductivity). After face identification, each component mass splits into tridiagonal lines; a matrix-free pressure solve applies these exact-form block systems in floating point to propose fluxes. All fluxes are rounded, insulating boundaries are zero, and remaining divergence is routed along axis 0 by a prefix correction. The checker tests exact integer zero divergence and equal positive terminal currents. The integrated complementary energy of normalized RT0 fluxes is exactly the rational sum of each cell's (left squared + left times right + right squared)/(3 times its conductivity), divided by squared terminal flux. Its reciprocal is a lower conductance bound. Numerical optimization tolerances do not enter either bound, although changing numerical libraries may change proposed trials slightly.

## Replay

Use NumPy and SciPy and an original, unmodified [PoreSpy fixture ZIP at a fixed revision](https://github.com/PMEAL/porespy/blob/f07cc80dd57355080866bb3489896a3e05626ddc/test/fixtures/test_berea.zip). No source image is redistributed here. Run:

```sh
sha256sum -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 python3 check.py test_berea.zip | cmp - replay.txt
```

The checker validates the compressed and raw bytes, repeats trial construction, verifies the exact energy/dissipation bounds and prints fixed outward intervals only after the assertions pass. Runtime is primarily the three Q1 solves and one RT0 pressure solve. The morphological envelope is synthetic and should not be read as physically calibrated uncertainty; the digital pore convention, nominal contrast and outer electrode conditions are explicit model choices.
