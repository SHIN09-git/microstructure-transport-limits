# Time-varying electrode contacts: symmetry removes affine drift; arbitrary drift destroys identification

Author-side checked design note for the patterned complete-electrode calibration, not an instrument recommendation, independent review or sample result. Practical contact variation is established ([Demidenko et al.](https://doi.org/10.1109/TBME.2011.2125790)). Our narrow issue is how the [high-pattern calibration](../layer-depth-cem-shape-aware-phase-null/README.md)'s error order changes when different patterns cannot be read simultaneously. The model below uses the same fixed material, footprint and grounding, with positive accretive local contacts constant on each electrode at each acquisition.

## Symmetric repetitions at a common reference state

Write the complete-electrode map as
C(c)=E*TE+diag(c_j/τ_j)−D* A(c)⁻¹ D
in the real reciprocal case, where D=Q_A T E and A=Q_A(T+c)Q_A on the active within-cell mean-zero subspace. For complex reciprocal phasors the left factor is the transpose partner E*TQ_A, not the Hermitian adjoint of D, but both have norm O(N⁻¹), by the projected smoothing bound in the [gapped model](../layer-depth-gapped-cem-variable-contact-third-order/README.md). Geometry, T, E, Q_A are fixed; only c changes with acquisition time. Uniform accretivity gives ||A(c)⁻¹||≤c_*^−1.

For exact antisymmetric contact changes c(t₀±s)=c₀±d(s), the average of the two *voltage responses to the same prescribed pattern* differs from C(c₀) applied to that pattern by operator error O(N⁻²||d(s)||∞²). The diagonal contact average is exactly c₀; in the resolvent expand
(A±D_c)⁻¹ = A⁻¹ ∓ A⁻¹D_c A⁻¹ + A⁻¹D_c A⁻¹D_c(A±D_c)⁻¹,
where D_c=Q_A d Q_A. Odd terms cancel and the remaining terms carry two O(N⁻¹) outer factors. All bounds are valid for complex reciprocal phasors; no positivity of the correction is needed. This does not assume contacts on different electrodes drift identically.

If c_j(t) are twice differentiable with uniform |c'_j|≤L, |c''_j|≤M on a window |t−t₀|≤δ, let c₀=c(t₀). The antisymmetric reference c₀±s c'(t₀) is admissible with at least half the original coercivity margin for sufficiently small δ L, and differs from actual endpoints by O(M s²). The map c↦C(c) is uniformly Lipschitz in cell sup norm (diagonal plus exact resolvent inequality), so averaging symmetric readings gives common-state effective voltage error
O(ε + M δ² + N⁻² L² δ²)
uniform for unit calibrated patterns, with ε the original per-acquisition RMS read error. For exact affine drift M=0; for no verified stationarity, the terms must be estimated or bounded, not assumed absent. A symmetric schedule can place each needed real quadrature at its two mirrored times around t₀; it needs two reads per pattern and unchanged material geometry. The existing O(N⁻³) calibration term adds to that error. Extrapolation is not a substitute for monitoring transient material changes or changes in grounding and imposed currents.

## Drift without bounds invalidates even exact spatial spectra

This is not just a proof limitation. For a layered, regularly segmented **uniform-contact** real sample, a full voltage vector under a spatial eigenpattern is a scalar Λ_s(c) multiplying that same pattern. For positive contact the exact gapless formula is Λ_s(c)=[∑p_m/(c+Z_m)]⁻¹; each λ_s is continuous and strictly increasing in c (differentiate, or diagonal compare). Fix finitely many distinct patterns at their own acquisition times, with contact inside the prior and freely changing between those times. Choose a slightly different positive layered slab with different target gain Z(κ), e.g. nearby uniform conductivity with the same type of positive collar prior. For each pattern separately, the new scalar map is continuous and has a strictly positive contact derivative. Thus there is a nearby c'_s for which that pattern gives **exactly the old full voltage vector**; for sufficiently small material change all c'_s stay admissible. The target gain is different despite identical noiseless multi-pattern observations. The same conclusion already holds in the simpler additive current law. This is a finite-pattern nonidentifiability demonstration under freely time-varying unknown contacts, not a claim for a simultaneous multi-pattern experiment or for calibrated constant drift.

Run `python3 check.py | cmp - replay.txt` for an exact rational scalar resolvent example of the cancellation and an ideal additive alias construction. No real time trace, drift variance, or instrument performance is measured.
