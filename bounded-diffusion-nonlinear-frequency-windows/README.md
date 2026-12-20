# Frequency windows of the weak nonlinear geometry marker

Author self-check; ideal same-D0, same-D1 geometry pair, not laboratory calibration. Follow-up to the [exact linear alias and nonlinear split](../bounded-diffusion-nonlinear-geometry-identification/README.md). The nonlinear electrochemical measurement context is [Kirk et al.](https://arxiv.org/abs/2209.03961). Here the common boundary variable is the prescribed concentration-like potential, and no additional kinetic/capacitive phenomena are assumed.

The pair's first-order transfer Q(s) is exactly common. Under boundary control, ΔQ2 is the mixed-minus-large second-harmonic current contrast per squared boundary amplitude. With an imposed first-harmonic current and constrained zero second-harmonic current, the boundary-output contrast per squared current amplitude is instead

    ΔZ2(s) = −ΔQ2(s)/[Q(2s) Q(s)²].

The first-order boundary swing is 1/Q(s) per unit current; its quadratic current contribution and the linear transfer of the second boundary harmonic must cancel. A fixed common voltage-concentration conversion can rescale results; different model calibrations are not covered.

## Endpoint analyses

With active volume V, equal subpopulation area A0 and small radius R, Q(s)∼V s and the [derived low-frequency coefficient](../bounded-diffusion-nonlinear-geometry-identification/README.md) gives

    ΔQ2(s) ∼ −16 D1 A0 R⁷ s⁴/(2835 D0⁴),
    ΔZ2(s) ∼ +8 D1 A0 R⁷ s/(2835 D0⁴ V³).

At fixed current amplitude I, low frequency diverges in first-order concentration swing I/(V s); in a fixed weak-amplitude range the current must shrink as O(|s|). Thus the normalized impedance law weakening from fourth to first power does not imply a proportionate measurement gain; actual low-frequency boundary second harmonics in this weak-drive comparison are O(|s|³).

For high frequency put t=R sqrt(s/D0), c=sqrt(D0), α=D1/D0, k=2+sqrt(2). The scaled contrast is ΔQ2(s)=A0 α c sqrt(s) Ψ(t), Ψ=q_1(t)+q_3(t)−2q_3(2t). In the sector |arg t|≤π/4, slab q_1 tends to q_inf=1/sqrt(2)−1/k exponentially, while

    q_3(t) = q_inf − (1/2+1/k²)/t − 2/(k³ t²) + O(t^(-3)).

Indeed the linear part is (1/sqrt(2))[coth(sqrt(2)t)−1/(sqrt(2)t)]. The normalized triple term is t∫_0^1 u² U_(2s)(u) U_s(u)² du with U_s(u)=sinh(tu)/(u sinh t). On u≤1/2 it is exponentially small times a polynomial in |t| (bound sinh(tu)/u by |t| exp(u Re t)). On u≥1/2 the normalized product is u^-1 exp(−k t(1−u)) up to uniform exponentially small errors. Expand u^-1 to quadratic order about 1, integrate complex exponential moments 1/(k t), 1/(k t)^2 and 2/(k t)^3; the integral remainder is O(t^-3) after the outer factor t. The slab has no u^-1 curvature factor, yielding only the constant term up to exponentials. Both the constant and t^-1 terms cancel in Ψ. Therefore Ψ(t)∼−1/(k³ t²), and the respective high-frequency contrasts decay as ω^-1/2 and ω^-2. Both normalized magnitudes tend to zero at both frequency endpoints and are nonzero at intermediate frequencies, so finite-frequency magnitude maxima exist.

## Illustrative computation only

With dimensionless R=D0=A0=α=1, the ideal boundary-controlled magnitude is about 0.0787 at ωR²/D0=5.4 and the ideal current-controlled magnitude about 0.00154 at 2.36. These are different input/output normalizations and selected strong test frequencies, not proof of global optima or estimates of a physical measurement ceiling. Without real kinetic and input constraints one should not prescribe these particular frequencies directly to an instrument.

Run `python3 check.py | cmp - replay.txt`. Numbers are deterministic local Simpson quadrature checks, not the analytic endpoint proof.
