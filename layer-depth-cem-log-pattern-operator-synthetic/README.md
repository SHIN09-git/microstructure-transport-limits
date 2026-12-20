# Reproducible complex boundary-block recovery from 25–31 phase patterns

Author-side synthetic test of the [log-pattern full-vector reconstruction](../layer-depth-cem-log-pattern-operator/README.md). This simulates known irregular top footprints and a laterally patterned **passive Robin termination below a homogeneous collar**, not a real laboratory device or a complete numerical certificate for an arbitrary material. It compares a coarse complete-electrode boundary-block estimate with the refined full-vector Schur calculation. The error checked in this script is **only the recovered low Fourier block**, not the full infinite-dimensional operator norm in the analytic theorem.

The collar has normalized depth 0.7 and complex conductivity 0.8+0.15i. Its interface is terminated by β(θ)=0.9+0.27i+0.55cos θ+0.23cos(2θ), with uniformly positive real part. The exact collar formula gives the continuum modal comparator using a symmetric Fourier truncation through ±44 at the lower interface. Local contacts are complex, positive-real-part, cellwise varying and fixed across all patterns. Known top footprints have relative fill deviations near 5 percentage points and center jitter. Phase-only drives are generated from the true sampled footprints, with explicit low-mode checks and actual voltage solved by projected complex GMRES.

| Cells | Complex patterns | Coarse low-block operator error | Refined low-block operator error | Refined contact RMS |
|---:|---:|---:|---:|---:|
| 256 | 25 | 4.59e−5 | 5.03e−7 | 5.70e−8 |
| 512 | 29 | 1.18e−5 | 6.96e−8 | 7.17e−9 |
| 1024 | 31 | 2.97e−6 | 1.00e−8 | 8.96e−10 |

The values above use 80 angular points per cell. The 48-point refinement shows the same improvement and changes refined absolute block errors by less than 1.2%. Each row uses the stated finite band, whose dimension increases with N. Thus the observed decrease in block error need not be exactly a factor eight. The errors are dimensionless and noise-free in this example; they do not validate measurement noise assumptions, real electrodes, uncertain footprints or a nonstationary contact law.

Run `python3 check.py | cmp - replay.txt` with NumPy and SciPy sparse GMRES. No data or randomness is downloaded; the script checks inequalities and records platform-insensitive outputs.
