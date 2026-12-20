# Distributed relaxation spectra have a 1/m information floor even with noiseless adaptive waveforms

Author-side checked proof; not independent review, experiment or priority claim. This completes the [integer-grid noise rate](../stack-pressure-discrete-spectrum-loglog-resolution/README.md) and [selectable-band noise rate](../stack-pressure-variable-frequency-spectrum-resolution/README.md) by adding the count of measured **scalar readouts**. Consider the exact quadratic calibration subclass, or direct diagonal curvature readouts with the same deterministic absolute error ε. Unknown spectra are arbitrary probabilities on a fixed positive interval; the curvature multiplier is bounded away from zero and infinity. For at most m scalar measurements, the deterministic minimax W₁ resolution is, up to constants and the fixed small-count saturation,

    max(1/m, log log(1/ε)/log(1/ε))   for integer harmonics,
    max(1/m, 1/log(1/ε))             for a selectable fixed positive band.

Raw strain/current notation is irrelevant: the claim is for the earlier integrated quadratic observable of a known model class. The lower permits any deterministic adaptive choice of allowed raw pressure waveform, including mixtures, and even allows arbitrary bounded linear tests of the transformed measure for the 1/m part. No randomized-query, general nonlinear, or practical instrument-cost claim.

## Exact noiseless adaptive lower

Use the [bi-Lipschitz positive reweighting](../stack-pressure-passive-spectrum-identification/README.md) to work in the transformed rate coordinate t=λ². Every probability there has an admissible physical preimage. For constant known curvature B₀ and zero linear sensitivity, raw cycle output for waveform u is linear in that transformed measure: Parseval gives the sum with weights |u_n|² of t/(t+s_n), multiplied by a fixed curvature factor. For any given deterministic adaptive strategy, choose M=2(m+1) equally spaced nodes in the fixed support interval and run its noiseless transcript on their uniform measure. Record the realized test rows; append a total-mass row of all ones. Call the resulting matrix A, with at most m+1 rows, and consider the compact polytope

    {v∈R^M : A v=0, −1≤v_i≤1}.

It has an extreme point. Every extreme point has at least M−rank(A) saturated coordinates: if more than rank(A) were unsaturated, a nonzero kernel vector supported on those coordinates would give two opposite feasible nudges, contradicting extremality. The two probability measures with weights (1±v_i)/M are nonnegative, have the same mass and give exactly the baseline answers to the recorded tests; induction on the history gives the same adaptive transcript even though their final laws differ. Their total variation is Σ|v_i|/M≥1/2. Any coupling must move at least that amount off the diagonal of the grid, whose minimum distinct-node separation is its mesh spacing. Thus W₁≥c/m, and bi-Lipschitz reweighting gives the same order for the physical rate law. This lower remains valid with even zero measurement noise. It concerns deterministic adaptivity; no minimax reduction across random seeds is used.

## Combine count and precision

The all-frequency lower bounds from the preceding two notes remain valid without a count restriction, so take their maximum with this floor. For the upper, cap the preceding constructive interpolation degree by a fixed multiple of m; for a raw quadratic assay a fixed number of signed quadrature-tone readouts produces each required diagonal response. The resulting approximation error is C/N with precision amplification no larger than in the previous proofs. Choosing N as the smaller of this measurement-budget degree and the noise-limited degree gives exactly the stated orders. The constants absorb the fixed cost of recovering each scalar curvature; these are measurement counts, not full cycling durations or model-fit compute.

Run python3 check.py and compare stdout with replay.txt. A small exact example constructs a saturated vector against two fixed harmonic rows plus mass, and checks the transport argument.
