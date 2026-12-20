# Whole boundary-map calibration with O(log N) patterns by reusing the full electrode vectors

Author-side checked stage theorem, not independently reviewed or tested on hardware. This refines the [quadratic-polarization boundary-map estimate](../layer-depth-cem-compressed-boundary-operator/README.md) using the complete voltage readout from each pattern rather than treating it as a single scalar. Its new step is a self-calibrating estimate of the **entire vector Schur correction** from already measured coarse Fourier columns and the two-sided collar tail. The [general literature on approximating relative continuum data](https://doi.org/10.1007/s00211-020-01170-8) remains distinct in geometry and assumptions.

## Result

Under the same fixed complex reciprocal, coercive layered-collar complete-electrode assumptions, including known mildly irregular footprints, unknown contacts fixed across drives and a constant isotropic positive-depth top collar, take N cells, h=1/N and let ε bound each full complex voltage vector's RMS read error. Choose Fourier cutoff M=ceil(C log N) for sufficiently large prior-dependent C and let P_M be the real Fourier basis through M, d=2M+1. The construction uses **d+2 complex patterns**, at most twice as many real quadratures, and returns a whole boundary operator with
||T̂−T||_{L²→L²} ≤ C [√(log N) ε + N⁻³ (log N)^(3/2)].
If the mean-zero current constraint is imposed, restrict this statement to the corresponding compression; otherwise grounding supplies the zero-mode read. This is deterministic electrode-to-boundary calibration, not interior material inversion or an optimal pattern count.

## Inputs already available with two high patterns and d Fourier probes

Let E extend a net current uniformly over the measured active footprints and Q_A project onto active currents with zero per-footprint mean. Put D=T_D(b) for the explicit homogeneous collar map at b=1/a, and B=T−D for the two-sided exponentially smoothing correction, with ||B P_{>M}|| and ||P_{>M} B||≤C e^(−cM). For T and its adjoint, ||T Q_A||≤Ch by collar H¹ smoothing and the active projection inequality. All geometry maps have uniformly bounded norms. The exact voltage formula for a phase-only pattern f, F=Ef, is
U= C_eff f + E* T F − E* T w + O_{RMS}(h³),   w=c⁻¹ Q_A T F∈Q_A L²,
where C_eff is diagonal with entries c_j/τ_j. This is the Schur-resolvent expansion of the gapped complete-electrode model; it is not a prescribed local-current approximation.

Use the two high-band-only phase patterns and one per real Fourier basis function φ_m, whose proxy F has low band exactly ηφ_m and a known high tail. The high calibration from the [shape-aware theorem](../layer-depth-cem-shape-aware-phase-null/README.md) gives:
* preliminary c_j to O(ε+h²) RMS, clipped to their coercive contact prior;
* preliminary high coefficient H=b/(κN) to O(ε+h²), clipped to its O(h) range; high scalar corrections further give H to O(ε+h³);
* from the full low probe voltage after subtracting the preliminary contact drop and high proxy, vectors V_m^0 approximating the true E* T φ_m to O(ε+h²) RMS for every |m|≤M. The estimate holds even with bulk scattering, since a high tail's response is exponentially shielded and the missing Schur operator is O(h²).

The early estimate b⁰=κN H⁰ therefore has |b⁰−b|≤C min(1,ε/h+h), with projection into a bounded range if necessary. This early estimate is used only to approximate a correction, not as the final homogeneous tail calibration.

## Estimate E*T on small mean-zero corrections without a new drive

For any computed w̃∈Q_A L² with ||w̃||≤C(h+ε), form the vector
𝓣(w̃) = E* D(b⁰) w̃ + ∑_{m in P_M} ⟨φ_m,w̃⟩ [V_m^0−E*D(b⁰)φ_m].
Since the basis is real, this coefficient convention also gives the correct complex linear extension. Algebraically it uses known collar behavior only on the high part of the input; the coarse columns replace its low part. There are three error bounds:
1. B P_{>M}: at most C e^(−cM)||w̃|| by the collar factorization.
2. Wrong b⁰ in D P_{>M} w̃: at most C |b⁰−b| h ||w̃||. The derivative multiplier of the high-projected unit-coefficient D stays uniformly bounded, so the same adjoint Poincaré estimate gives ||D(1) P_{>M} Q_A||≤Ch. The early b⁰ error and bounded projection make this term O(ε+h³).
3. Coarse column errors: ||P_M w̃||≤Ch M||w̃|| because, for a unit low trigonometric test φ, ||Q_A φ||≤Ch||φ'||≤Ch M. Hence the coefficient ℓ¹ norm is at most C√d h M ||w̃||; multiplied by O(ε+h²) per column this is O(ε+h³) for M∼log N and ε≤1.

Thus 𝓣(w̃) estimates E*T w̃ to O(ε+h³) RMS, with no additional measurements. This uses the **small size and active-cell zero means** of the correction; it is not a cubic approximation to E*T on all inputs from coarse columns.

## Refine contacts, then the measured trace columns

Use one high probe to refine c_j. Compute w̃=c⁰,⁻¹ Q_A[H⁰ W_N F] from its known high spectrum; the proxy and clipped H⁰ give ||w̃||=O(h) and ||w̃−w||=O(ε+h²). For the contact-estimation factor, the true high projected field is pointwise O(h), so RMS error in contacts suffices. As w̃−w is in Q_A, E*T applied to it costs only O(hε+h³). Add 𝓣(w̃) back to this high voltage, subtract the **refined** calibrated high additive vector, and demodulate by the unit-modulus f. This gives contact entries to O(ε+h³) RMS (multiply the recovered effective contact by each measured τ_j and clip within the prior). Using the improved H here is essential; using H⁰ would leave an h² vector error.

For each measured low basis φ_m, interpolate V_m^0 at footprint centroids, obtaining ṽ_m that approximates v_m=Tφ_m in H¹ to O((1+M)h+ε/h). The proof is the same midpoint-averaging bound as in the scalar heterogeneous result: v_m has C¹ bounded uniformly and C² bounded by C(1+M) via the explicit D plus smoothing B; exact centroid values differ from footprint averages by O((1+M)h²). Combine η ṽ_m and the high proxy in Q_A, and multiply by preliminary c⁰,⁻¹ to form w̃_m. E*T applied to w̃_m−w_m is O(ε+(1+M)h³), because their L² error is O((1+M)h²+ε) and the difference has active-cell mean zero. The bound on the error from preliminary contacts again uses the true field's pointwise O(h) before multiplication. Add 𝓣(w̃_m) to the voltage, subtract the refined contact and high proxy, and divide by η. This yields new **full active averages** of Tφ_m, accurate to O(ε+(1+M)h³) RMS individually.

## Complete the low block and high reference

On the d-dimensional trigonometric space, the sampled active-mean map φ↦E*φ is uniformly well conditioned for M∼log N: extend these active means constantly over each full cell, then the difference from φ in L² is ≤Ch||φ'||≤Ch M ||φ||. Thus its least-squares inverse is bounded with constants independent of N. The unknown high-frequency output tail of Tφ_m comes only from B and is exponentially small in M. The refined vectors give **each entire column** of P_M T P_M in Euclidean norm with error O(ε+M h³+e^(−cM)). Stacking d columns gives operator error at most √d times this, rather than the factor d from entrywise polarization. No cross-pattern scalar quadratics were measured.

Use the recovered diagonal entry at Fourier index M to estimate b independently at better absolute precision: multiply its modal gain by κM, with reference bias O(M exp(−cM)). Use this b̂ in the known collar multiplier above M, where its amplification is only O(1/M). The cross and high B blocks are exponentially small. Taking C in M∼C log N large enough proves the stated bound. All clipped and measured quantities concern the same fixed material and contacts. No variation of electrode footprints between patterns, arbitrary in-footprint contact structure, zero-depth collar or experimental reproduction is included.

Run `python3 check.py | cmp - replay.txt` for exact rational checks of the algebraic coarse-column replacement and logarithmic-pattern count. This checker verifies the linear algebra identity, not a numerical operator norm test of a device.
