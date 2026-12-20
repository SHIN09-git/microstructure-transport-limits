# A two-point passive compatibility audit of raw epoxy DMA channels

Author self-check/reanalysis, not new measurements. Data credit: Mahdi Tayyebati, [DTU dataset 10.11583/DTU.34023324](https://doi.org/10.11583/DTU.34023324), CC BY 4.0, repository input pinned at [ceb1bde](https://github.com/MahdiTBT/sgw-tts/tree/ceb1bdecac993c671e609a3f28a68c9b01ef80ec/new_method/Data). The accompanying [SGW-TTS benchmark](https://github.com/MahdiTBT/sgw-tts/tree/ceb1bdecac993c671e609a3f28a68c9b01ef80ec) calibrates an alignment objective and fits a positive Prony comb; this audit instead asks whether a few raw same-sweep readings are compatible with *any* positive spectrum within a stipulated error box. This is a stronger model requirement than causality alone and is not an audit of their resulting fit, source measurements, or headline comparison.

## Exact, fit-free passive test

For a stationary generalized Maxwell transfer in the convention with positive loss,

    C(s)=C0+η∞ s+∫ s/(s+r) dμ(r),  C0,η∞≥0, μ≥0, r>0.

Assume the defining integrals converge at the tested frequencies; no finite mode count, rate bounds, or plateaux need be supplied. Let C_i=S_i+iL_i at s_i=iω_i. The divided-difference matrix (C_i−conj C_j)/(s_i−conj s_j) is Hermitian positive semidefinite: it is the sum of a positive constant matrix η∞ and the integral of Gram kernels r/((s_i+r)(conj s_j+r)). This is the usual Pick-kernel positivity specialized here to passive relaxation, not a new interpolation theorem. Its 2-by-2 determinants require

    (S2−S1)²+(L2−L1)² ≤ ((ω2−ω1)²/(ω1 ω2)) L1 L2.

The same test applies to −C(s)/s, represented by a real constant plus negative reciprocals with nonnegative weights; at iω this gives (S,L)↦(−L/ω,S/ω). Independently S is nondecreasing since every storage term is. For comparison with real/imaginary interconversion, see [Booij–Thoone](https://doi.org/10.1007/BF01520701); the determinant here is a direct necessary finite-window inequality, not use of an approximate derivative relation. A frequency-independent shift of a sweep leaves the modulus-domain determinant test invariant (only the pair frequency ratio enters), and constant positive scale changes of both channels do not remove a violation. Changing data or modeling variable temperature within the sweep can.

If each true S,L may differ by at most a fraction e of the corresponding **observed** positive reading, the least possible absolute channel difference is max(0, abs(diff_obs)−e sum(abs(observed))). The right-hand side has upper bound computed from observed loss values times (1+e)². If the two squared lower differences exceed that bound, even independent component choices inside the box cannot satisfy a positive-spectrum model. For the inverted transform the scaling by fixed ω preserves each relative box. Hz values from the exported file can be used in place of rad/s here since the determinant uses a ratio and the transformed channels have a common unit scaling. The exact checker takes the printed frequencies as fixed. This test is only necessary, so passing it is not a model fit or proof of superposition.

## Selected, exactly reproduced raw-witness results

Each entry uses two rows of a single nominal setpoint sweep; row numbers are zero-based instrument data indices, not temperature. The box thresholds below are conservative rounded lower bounds, not fitted uncertainty.

| Setpoint | Rows | Test | Even this relative component box is infeasible |
|---|---:|---|---:|
| 25 °C | 53, 55 | modulus determinant | 2.2% |
| 75 °C | 0, 2 | modulus determinant | 1.5% |
| 80 °C | 0, 5 | modulus determinant | 5.9% |
| 85 °C | 0, 5 | modulus determinant | 6.1% |
| 100 °C | 57, 58 | modulus determinant | 3.7% |
| 105 °C | 51, 57 | storage monotonicity | 18.3% |

For example the actual specimen-temperature fields of the 85 °C setpoint rows are about 83.1644 and 82.8610 °C. Nothing establishes a true 6.1% instrument error, identifies its cause, refutes thermorheological simplicity, or treats the two channels as statistically independent. These raw sweeps use one specimen with changing reported temperature; several possible sources include nonstationarity, limits of the constitutive class, and metrology. Row selection is a descriptive audit, not a significance test. Before using a spectrum as material ground truth, the useful next control is repeat measurements under a tight measured specimen-temperature hold, with a calibrated complex uncertainty model and frequency-dependent systematic errors. These conditional rejections do not determine how much an aggregate best-fit master curve must change.

Run `python3 check.py | cmp - replay.txt` for exact rational witness certification. To verify the copied input rows against their source, clone and check out the cited upstream revision, run `python3 check.py /path/to/sgw-tts | cmp - replay.txt`. Only the columns and rows required for these claims have been reproduced here, with license attribution.
