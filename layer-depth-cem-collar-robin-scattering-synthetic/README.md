# Synthetic collar with lateral Robin scattering: recovering the lost low-mode trace

Author-side sampled complete-electrode check of the [heterogeneous collar protocol](../layer-depth-cem-heterogeneous-bulk-collar-shield/README.md). This is not a full laterally heterogeneous bulk simulation, experiment, or continuous numerical certificate. The lower termination is the explicit passive **patterned Robin** admittance below one homogeneous collar. This is a controllable case of genuine mode scattering; it is not Onsager's sample. The underlying exact mixed-collar formula is derived [here](../layer-depth-cem-complex-heterogeneous-collar-factor/README.md).

Take a top collar of depth 0.36 and scalar conductivity 0.8, with bottom Robin coefficient 0.9+0.55 cos(θ)+0.23 cos(2θ), bounded below by 0.12. The top map is T_D+S(L+β)⁻¹S, with the Robin term evaluated by a truncated Fourier solve (44 modes in each sign by default). The fundamental target gain is about 1.2649189623. The L² norm of the scattered part of the fundamental voltage is about 0.26719, so this response is demonstrably not a scalar multiple of the input mode. Uniform grounding of a homogeneous underlying body is not substituted. The irregular top footprints, contact variation, three phase-only inputs, sampled angular CEM and mode target coefficient 0.16 follow the [irregular CEM test](../layer-depth-phase-null-irregular-cem-synthetic-grid/README.md).

Representative 96-angular-points-per-cell dimensionless results:

| Cells | Affine fit before Schur correction | Schur using full centroid-interpolated trace | Schur imposing a single-mode trace |
|---:|---:|---:|---:|
| 256 | 3.89e−5 | 4.09e−7 | 5.25e−7 |
| 512 | 9.93e−6 | 5.24e−8 | 1.78e−7 |
| 1024 | 2.47e−6 | 6.57e−9 | 4.98e−8 |

The full-trace correction decreases near a factor eight per doubling on this sequence. In the finest case the single-mode substitute leaves over seven times the absolute error shown by the full trace; at coarser levels fortuitous cancellation can temporarily mask the wrong model. The 48-point angular grid independently shows the rate, and changing the Robin cutoff from ±44 to ±56 in one replay does not affect the displayed target/correction appreciably. Neither refinement certifies the exact physical gain in a real fixture. Measurements would need calibrated phase/nets, known cell shapes and a valid stable-contact model.

Run `python3 check.py | cmp - replay.txt` with NumPy and SciPy's sparse GMRES. The code uses only manufactured dimensionless input, checks the angular and boundary residuals, and logs inequalities rather than exact decimals.
