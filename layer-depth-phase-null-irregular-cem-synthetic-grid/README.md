# Synthetic irregular CEM test of shape-aware phase-only nulls

Author-side numerical test of the [shape-aware contraction and calibration theorem](../layer-depth-cem-shape-aware-phase-null/README.md), not evidence of real instrument accuracy, not a fit, and not an independent continuous PDE certificate. The bulk and phasor units are those of the [regular complex test](../layer-depth-gapped-cem-complex-synthetic-grid/README.md). Here electrode center offsets and fill fractions vary deterministically between cells; the largest specified fill deviation stays near 0.05 independent of N (center displacements reach 0.024 of a cell). Contacts also vary across cells and between real and imaginary parts, but are held fixed across the drives.

On each discrete angular grid the actual footprint masks are known to the algorithm. The algorithm forms three **unit-modulus** step-current patterns using the measured footprint geometry: two exactly nulled low-band patterns and one with only the desired fundamental in the low band, of fixed coefficient 0.16. It then drives **net electrode currents**, not the proxy local densities. A projected complex GMRES solve enforces equipotential active cells in the sampled complete-electrode model. The support and phase constraints on the proxy patterns, the residual of actual equipotential voltage, and the high-mode separation are checked on every run.

The exact transfer target at the fundamental is 0.5343270042−0.0605222030i. Representative absolute complex-gain errors at 96 angular points per cell:

| cells | affine collar/contact fit before Schur correction | shape-aware corrected error |
|---:|---:|---:|
| 128 | 2.53e−5 | 1.70e−7 |
| 256 | 6.43e−6 | 2.17e−8 |
| 512 | 1.63e−6 | 2.76e−9 |
| 1024 | 4.06e−7 | 3.43e−10 |

The angular refinement at 48 points per cell gives the same observed orders and corrected errors within 2% on this sequence. Both refinements model the corresponding sampled footprint; they are not certified error enclosure for one continuous sample. This does not estimate unknown geometry, unmeasured electrode placements or sample noise. Fixed finite spatial bandwidth, known local geometry, a positive constant-depth collar and the model's piecewise-constant contacts remain required.

Run `python3 check.py | cmp - replay.txt` with NumPy and SciPy's sparse GMRES. The script fixes OpenBLAS to one thread, uses no external data or network, and validates inequalities and observed rate ratios rather than requiring bitwise exact floating point results.
