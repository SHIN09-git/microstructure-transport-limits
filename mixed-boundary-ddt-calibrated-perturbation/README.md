# One calibrated type-selective perturbation resolves the mixed diffusion ambiguity

Research note, author checked, not peer reviewed. This follows the [exact mixed planar diffusion ambiguity](../mixed-boundary-ddt-factor-four/README.md). A complementary boundary switch was one mathematical option. Here a second observation can instead keep the boundary labels fixed and apply **known unequal type-specific time dilations or conductance scalings**. Conversely, repeating a test that rescales both types alike adds no structural information, and a type-selective effect with an **unknown** dilation need not calibrate itself from the two spectra. This is an ideal controlled-history statement. For example, [Song and Bazant's Fig. 4](https://doi.org/10.1103/PhysRevLett.120.116001) uses a transmissive Nernst-boundary-layer interpretation of a vanadium-flow spectrum; we do not infer an unobserved reflective population or assert that this assumed selective perturbation is available for that cell. No original raw data or calibration trials were used.

## 1. A calibrated two-state identification criterion

Let D_r push time τ to rτ. The first compactly supported physical measures have effective signed ν_0=μ_T+(D_4−I)μ_B. Suppose a second test retains exactly these physical subpopulations, changing each transmissive diffusion time by a known factor p>0 and each blocking time by q>0, and their conductance weights by known positive factors A_T,A_B, respectively. The new effective signed measure is `ν_1=A_T D_p μ_T + A_B D_q(D_4−I) μ_B`. Normalize its time and amplitude by the known transmissive changes, and set r=q/p, γ=A_B/A_T. Then
```
ζ = (1/A_T) D_(1/p)ν_1 − ν_0
  = (γ D_r−I)(D_4−I) μ_B.
```
The two exact spectra determine their two effective signed measures by the compact-support transform injectivity. They determine both physical populations whenever `(r,γ)≠(1,1)`. Indeed D_4−I is injective on compact positive-time supports. If γ≠1 the other factor is injective on all finite signed measures with a bounded TV inverse by a geometric series, using D_r or D_(1/r) according to which scalar multiplier is less than one. Its norm is at most 1/|γ−1|. If γ=1 and r≠1, D_r−I is still injective on a known compact positive-time interval: a measure invariant under a nontrivial dilation, with compact support bounded away from zero, must vanish by iterating until the supports are disjoint. For r=γ=1 identifiability is exactly that of the first test alone; in particular any earlier ambiguity persists no matter how broad the two spectra are. Pure time or amplitude common rescalings therefore do not help by themselves.

## 2. Quantitative comparison of decoded measures, not inversion from noisy spectra

If σ is supported on [L,U] and r≠1, take an integer k with `k |log r| > log(U/L)`. The two supports of σ and D_r^kσ are disjoint, so
```
2||σ||_TV = ||(D_r^k−I)σ||_TV
 ≤ k ||(D_r−I)σ||_TV
```
by telescoping and the TV isometry of dilations. This gives a quantitative bound on the inverse of D_r−I restricted to a compact support. Apply it first on [a,4b] to (D_4−I)μ_B when γ=1, and then on [a,b] with r=4. Together with the geometric series case, the two calibrated tests therefore bound physical measure discrepancies from decoded exact-measure TV discrepancies. An analytically ill-conditioned spectral inversion is a separate step, not made stable by this algebra alone.

The loss of contrast as the perturbation becomes common is real in the data domain. Take two inequivalent physical mixtures with identical first spectrum as in the factor-four identity. Their second normalized spectral difference is the T-transform of `(γD_r−I)(D_4−I)Δμ_B`. On any fixed compact frequency band around r=1,γ=1 it is bounded by a constant times `|γ−1|+|log r|`: the difference of nearby time dilations against the smooth kernel is uniformly Lipschitz in log time on the fixed positive interval. So a small calibrated perturbation cannot automatically separate those physical alternatives at a fixed nonzero noise level. This argument does not assume TV changes continuously under dilation of spike measures.

## 3. An unknown time dilation is not identified by two exact spectra

Keep normalized A_T=A_B=1, p=1, and suppose r itself is unknown but >1. Fix r_1>1, an integer m≥2, and a positive compactly supported small nonzero measure μ. Set r_2=r_1^m and
```
S = Σ_(j=1)^(m−1) D_(r_1^j) μ.
```
Compare two models whose (μ_T,μ_B,r) are respectively `(S, μ+S, r_1)` and `(D_4 S, μ, r_2)`. They have the same ν_0 by cancellation. Their second differences also agree, since
```
(D_(r_1)−I)(μ+S)=(D_(r_2)−I) μ
```
by telescoping, and dilations commute with D_4. Their transmissive weights agree exactly, yet their blocking weights differ by factor m and their selectively changed time factor is different. They can satisfy the same known base support provided it admits supp μ and all displayed dilates (for one atom at τ, b≥4r_1^(m−1)τ suffices with a≤τ; likewise smooth packets are possible with room). The example does not challenge a calibrated r and does not make claims under arbitrarily narrow fixed ranges of time or r. Its purpose is to distinguish an independently characterized selective perturbation from a fitted new parameter that merely trades against hidden population.

## Replay

Run `python3 check.py | cmp - replay.txt`. It verifies the nonnegative two-state aliases, the compact-support telescope and the reciprocal geometry factors with exact rational times and weights. No experimental selectivity or device resolution is inferred from the algebra.
