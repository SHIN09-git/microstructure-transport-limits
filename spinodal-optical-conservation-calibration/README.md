# Calibrating a nonlinear phase-field intensity sensor by concentration conservation

Research draft, author checked; no independent review or microscope experiment.

The [two-tone constitutive readout](https://github.com/SHIN09-git/microstructure-transport-limits/tree/0661b436cef21f82a2b073c134d4e54c621fc970/spinodal-two-tone-identification) needs calibrated concentration, while [image-based phase-field inversion](https://web.mit.edu/braatzgroup/Zhao_PhysRevLett_2020.pdf) motivates asking what is identifiable from images. Here the pixel value is a time-invariant unknown **pointwise** monotone transform of concentration. Conservation itself identifies the inverse sensor curve up to affine concentration units, with two snapshots per weak harmonic test and without taking spatial or temporal derivatives of images. Spatial blur, chemical loss and unknown time-dependent drift are not included in the main assertion.

## Setup and uniqueness of a conserved state coordinate

Suppose a scalar conserved periodic model has a smooth evolution near each spatially homogeneous state m, preserves the spatial integral of c, and on a chosen Fourier mode k has real growth rate Λ_k(m) not zero. These assumptions hold in the earlier Cahn–Hilliard class for a sufficiently high fixed k on a compact range, because Λ=−B k²−A k⁴ and A has a positive lower bound. Let the observed image y=h(c) with h smooth strictly increasing and h' bounded away from zero on the range. Its inverse is g=h⁻¹. The unknown output may have nonlinear composition sensitivity; it is not assumed proportional to c.

If another smooth monotone transform of y, written K(c), had conserved spatial mean on *all* nearby such prepared trajectories, then K must be affine. Indeed initiate c=m+ε cos(kx). Conservation removes the K'(m) term in the spatially averaged time derivative exactly. The ε² coefficient is K''(m) Λ_k(m)/2 by the linear response and ⟨cos²⟩=1/2, where brackets are spatial mean. It must vanish, so K''=0 across the connected interval. This proof uses multiple base compositions and controllable weak perturbations, not a single image sequence.

## An explicit two-snapshot calibration

At each sensor baseline y₀, preferably prepare initial y(x,0)=y₀±ε cos(kx) by input calibration, or use a weak physical harmonic for which the leading observed shape and amplitude are measured. Let Y₀ and Y_T denote spatial image means and let a₀ and a_T be cosine amplitudes of the same registered mode, sampled at t=0 and at known fixed T>0. Write again m=g(y₀), λ=Λ_k(m). For the first preparation protocol the true initial concentration is m±g'(y₀)ε cos(kx)+O(ε²); for both, the exact concentration mean is held constant *within* each experiment. Expansion at fixed T, using smooth dependence on perturbation strength and exact conservation of the linear-in-c term in h, gives
```
Y_T−Y₀ = h''(m) α² [exp(2λT)−1]/4 + O(ε³),
a_T²−a₀² = h'(m)² α² [exp(2λT)−1] + O(ε³),
```
where α=±g'(y₀)ε for an observed-mode preparation and the leading true concentration amplitude in the other protocol. With ±ε preparations average the numerators and denominators separately; if the fixed-time maps admit fourth-order amplitude remainders then odd cubic terms cancel and both remainders become O(ε⁴). Consequently the exact weak-amplitude limit is
```
(average(Y_T−Y₀)) / (average(a_T²−a₀²))
              = h''(m)/(4 h'(m)²) = −g''(y₀)/(4g'(y₀)).
```
This formula is for a centered weak-amplitude pair and the ratio at a measured homogeneous baseline. It remains correct although the initial true mean under a nonlinear inverse h may differ from m at O(ε²): conservation holds separately in both runs and cancels those contributions from the difference of image means. A real nonzero rate at that m ensures the denominator has a nonzero leading coefficient. One can choose a stable k and T so that exp(2λT)−1 is uniformly separated from zero on a compact range, rather than estimate an unstable large excursion.

Thus recover (log g')' as a function of y₀, integrate once to determine relative g', and integrate again for g. Two independent concentration standards, or equivalent scale and offset information, fix the unavoidable affine gauge. The two times need not approach one another: only a change of mode amplitude is needed at each baseline. No constitutive f, M or κ enters the ratio except the nonzero-amplitude evolution and conservation.

## Deterministic error and limitations

If the measured means and amplitudes have bounded absolute errors δ, sufficiently smooth controlled ± preparation and a uniform lower bound for the normalized denominator give error O(ε²+δ/ε²) for the recovered log-slope. Indeed the numerator noise is O(δ), while squaring an O(ε) amplitude adds O(εδ+δ²); for δ≪ε² the ratio is stable at the displayed scale. Set ε≈δ^(1/4) for an O(sqrt δ) upper construction. Integrating normalized inverse calibration carries a comparable bounded-interval error when g' remains separated from zero. This is not an optimal instrument precision statement. The preparations must use the same static optical response; concentration leakage, unknown mean offsets drifting between snapshots, phase errors in measuring the harmonic, or nonuniform spatial contrast can invalidate the formula.

If an additional static **linear** image blur occurs after h and preserves spatial mean, the observed first harmonic is multiplied by its known transfer factor at k; divide the squared amplitude difference by the squared modulus of that factor. If it is not known, one fixed-k ratio instead estimates (−g''/g') times an unknown factor |P_k|⁻². A transfer zero makes the proposed calibration unavailable. Spatial nonlocal contrast before the nonlinearity, arbitrary optical drift and hidden fields are separate models. Recovered concentration still retains the chemical-potential representation ambiguity described in the [variational consistency result](https://github.com/SHIN09-git/microstructure-transport-limits/tree/1c629eeb4b5a4a842d152ac0acb15aab389c18cb/spinodal-variational-consistency); this procedure calibrates only the state coordinate.

Run `python3 check.py | cmp - replay.txt`. The check verifies the Taylor ratio exactly for a polynomial sensor and its inverse differential relation. No covered materials dataset, optical resolution, or publication ranking is implied.
