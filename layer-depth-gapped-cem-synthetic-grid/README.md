# Reproducible layered complete-electrode smoke test with 50% gaps

Author-side computational check of the [gapped third-order correction](../layer-depth-gapped-cem-variable-contact-third-order/README.md). This is a dimensionless synthetic periodic slab, **not** a fit to Onsager et al., a prototype, a verified continuum numerical certificate, or a stochastic confidence interval. The analytic bound is in the preceding note; numerical observations here help catch normalization and Schur-correction mistakes.

The depth coefficient from top to bottom is r=4,0.36,2.25 on normalized layer thicknesses 0.28,0.30,0.42, respectively; lateral fundamental κ=1, half of each cell covered by a centered electrode, spatially varying positive contacts. The contact-free fundamental gain is 0.5426299767 from the exact one-dimensional constant-piece transfer formula. The synthetic high patterns use fractions 1/8 and 1/4 and directly check that their coefficients are separated; the preceding theorem also gives a conservative recipe for a more general filling-fraction interval. The numerical electrode operator uses midpoint cells, a sampled periodic Fourier multiplier, and CG for the projected complete-electrode correction. It controls net cell current, not local current density, and verifies voltage constancy on each discrete active interval and solver success. The Fourier multiplier approximation is refined from 48 to 96 points per cell. The data amplitudes and errors are dimensionless.

Representative noise-free results (96 angular points per cell):

| cells | uncorrected gain error | corrected gain error | contact RMS error |
|---:|---:|---:|---:|
| 64 | 5.52e−5 | 9.23e−6 | 8.76e−6 |
| 128 | 1.64e−5 | 1.13e−7 | 1.23e−6 |
| 256 | 4.16e−6 | 1.43e−8 | 3.08e−7 |
| 512 | 1.05e−6 | 1.81e−9 | 7.73e−8 |

Here “uncorrected” means the first affine fit that already subtracts the known-shape collar proxy, **but omits** the leading Schur terms. The apparent transition at 64 cells includes lower high-pattern wavenumbers and residual collar effects; the 128→256→512 ratios are near 4, 8, and 4 respectively. On this sequence the two midpoint refinements agree within 1% on corrected absolute error. In one prescribed deterministic perturbation ≤10⁻⁵ per real quadrature component, the corrected gain error at 256 cells was about 8.74e−8 and contact RMS about 3.55e−6; cancellation for that example is not the general adversarial accuracy guarantee. This is one synthetic coefficient family, not a validation of contact independence, gap regularity, or practical measurement conditions.

Run `OPENBLAS_NUM_THREADS=1 python3 check.py | cmp - replay.txt` with NumPy and SciPy (sparse `cg` exposing `rtol, atol`). The replay logs robust checks rather than platform-sensitive decimal stdout. No source data, randomness, network or hardware is required.
