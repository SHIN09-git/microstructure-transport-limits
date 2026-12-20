# Quantized phase test: known leakage can be removed without re-driving the array

Author-side synthetic replay of the [calibrated pattern-error correction](../layer-depth-cem-calibrated-phase-error-cancellation/README.md). Same patterned passive termination, uncertain contact values, known irregular footprints and full-vector complete-electrode solve as the [unquantized reference](../layer-depth-cem-log-pattern-operator-synthetic/README.md). Every ideal phase is rounded to one of 256 levels. The simulated hardware applies the rounded currents; the correction knows exactly those actual net-current phasors. Their induced low Fourier mixing is **not zero** before correction. No waveform, manufacturing, bulk or phase uncertainty beyond this explicit deterministic perturbation is simulated.

The code records the actual mixed low-band matrix, recombines the measured **voltage vectors** with that matrix and the high leakage coefficients, and verifies both exact low normalization and exact high cancellation to floating evaluation. It discards any ideal-current assumption after acquisition. At each tested size it checks that the artificial high currents remain pointwise nonzero, the high demodulated proxy means have separated gap >3.9 in the normalized model, and the max high proxy is bounded on the sampled grid. This is the directly checkable, not the uniform worst-case, condition of the analytic theorem.

Complex Fourier-block error, 80 angular points per cell:

| cells | measured complex patterns | refined block error |
|---:|---:|---:|
| 256 | 25 | 5.03e−7 |
| 512 | 29 | 6.96e−8 |
| 1024 | 31 | 1.00e−8 |

The second grid at 48 points per cell agrees in corrected error within 1.2% for the tested rows. These values are practically the same as the unquantized synthetic comparator; this is an illustration for one array and one calibrated quantization, not a general bit-depth claim. It does not assume current calibration from a commanded setting alone. Unknown phase drift, footprint errors, and time variation across the voltage acquisitions can invalidate exact source recombination.

Run `python3 check.py | cmp - replay.txt` with NumPy and SciPy sparse GMRES. The target is the synthesized Robin Fourier block, not an experimental sample or an enclosure of the full continuum operator.
