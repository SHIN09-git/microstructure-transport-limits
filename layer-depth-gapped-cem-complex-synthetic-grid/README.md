# Complex gapped-electrode numerical check: the magnitude substitute retains a quadratic bias

Author-side synthetic test of the [complex transpose-symmetric Schur correction](../layer-depth-complex-gapped-cem-third-order/README.md); not an independent check, experiment, or continuum numerical certificate. This uses the same [geometry and normalization as the real test](../layer-depth-gapped-cem-synthetic-grid/README.md), with r from top to bottom 4+1.08i, 0.36+0.11i, 2.25+0.67i and cellwise contacts with a varying imaginary part. Temporal frequency is implicit and fixed; spatial Fourier indices vary. The complex contact-free target from the exact layer transfer is 0.5343270042−0.0605222030i.

A piecewise active/contact operator controls cell-integrated currents and is solved using preconditioned complex GMRES. It checks complex electrode voltage constancy on the sampled active interval, and the scalar reconstruction uses the same three modes and two-step calibration. The comparison replaces only the required reciprocal **bilinear** quadratic terms by Hermitian magnitude-square substitutes, keeping the true simulated data unchanged.

| Cells | Correct complex Schur term | Magnitude-square substitute | No Schur term |
|---:|---:|---:|---:|
| 128 | 9.00e−8 | 3.29e−6 | 1.49e−5 |
| 256 | 1.14e−8 | 8.40e−7 | 3.78e−6 |
| 512 | 1.44e−9 | 2.12e−7 | 9.51e−7 |

These dimensionless complex-modulus errors are from the 96-angular-points-per-cell discretization. The 48-point refinement gives the same observed orders; the two corrected-error values agree within 1% on the three grid levels. The corrected term reduces by approximately eight per doubling while the magnitude substitute reduces by approximately four. At 256 cells a single deterministic quadrature-error vector of component amplitude at most 10⁻⁵ gave complex gain error about 2.93e−7 for the correct term; that example is not a probabilistic or worst-case claim.

Run `python3 check.py | cmp - replay.txt` with NumPy and SciPy's sparse GMRES (`rtol, atol` arguments). No network, hardware or randomness is required. The code restricts OpenBLAS threads for reproducibility and uses inequality checks instead of requiring identical floating point decimals.
