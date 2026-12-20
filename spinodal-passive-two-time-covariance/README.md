# Passive spinodal inference from two-time correlations: separating drift, process fluctuations and detector noise

Research draft, author checked; no independent review or experimental dataset.

[Time-resolved spinodal SAXS](https://doi.org/10.1103/PhysRevE.60.4473) uses growth-rate fits for scattered intensities, and [X-ray photon correlation spectroscopy](https://journals.iucr.org/s/issues/2014/05/00/vv5086/) distinguishes two-time intensity correlations in nonstationary experiments. This note derives an exact finite-snapshot inference using a passive linearized Cahn–Hilliard–Cook field. The stochastic fluctuation law need not be presumed known. This is a complementary readout to the [actively prepared two-tone experiments](https://github.com/SHIN09-git/microstructure-transport-limits/tree/0661b436cef21f82a2b073c134d4e54c621fc970/spinodal-two-tone-identification), not a reanalysis of the cited SAXS samples.

## Model and what one-time intensities miss

For one nonzero spatial Fourier mode q let the centered field amplitude at times t have a scalar real propagator Φ(t,s)>0, with linear stochastic evolution
```
X_t = Φ(t,s) X_s + η_(t,s),    Φ(t,s)=exp(∫_s^t r_q(u) du).
```
Innovations are centered, independent of earlier field and detector errors, with arbitrary variance as a function of the window. This includes time-dependent additive Cook noise. Record Y_t=G_q X_t+e_t with fixed unknown complex transfer G_q, nonzero observable mode, and independent fresh additive measuring errors e_t, centered, variances unknown and allowed to vary. At least population two-time covariances (or estimates from repeated independent realizations, with separate uncertainty) must be available; a single evolving image does not generally estimate them exactly. Phase-resolved mode covariances may include a conjugate; write C_(t,s)=E[Y_t conj(Y_s)] for t>s. Under the model it is positive real when signal variance is positive and gain has fixed phase.

With no detector error the marginal variance S_q satisfies S'_q=2r_q S_q+Q_q for a suitable noise intensity Q_q≥0. With arbitrary Q_q, even a whole one-time structure-factor curve cannot distinguish r_q: any smaller r_q can be offset by a larger nonnegative Q_q. Thus the ability to read a mean spectrum or its maximum is not the ability to fit a drift when not assuming the fluctuation law.

## Three snapshots recover propagator; four separate process and detector variances

For r<s<t the cross-covariance is C_(t,r)=|G_q|² Φ(t,r) S_r. Independent detector noise never enters a covariance between different frames. Hence
```
Φ(t,s)= C_(t,r)/C_(s,r).
```
A single earlier anchor frame suffices. Its signal variance cancels, as do blur and subsequent process innovations. It must not have zero signal. For any interior frame s bracketed by r<s<t, its imaged **signal-only variance** is
```
V_s=|G_q|² S_s = C_(t,s) C_(s,r) / C_(t,r).
```
Its detector noise variance is Var(Y_s)−V_s. For adjacent interiors s,t in a four-frame interval with earlier r and later u, the imaged process-injection variance is Q_(t,s)^image=V_t−Φ(t,s)² V_s; the variance in physical concentration units still needs the absolute gain calibration. Same-time detector variance is only identified in the image units, which is what a camera-noise assessment requires. "Four frames" means four **population time indices**, not four independent samples.

Without extra detector calibration the endpoints are generally not identified. At the first t₀ one can vary V₀ within [C_(1,0)²/V₁, Var(Y₀)], changing the first propagator and first process-injection variance while keeping all cross moments and the imaged variance record unchanged. At the last t_n, once the incoming propagator is recovered, one can vary V_n between Φ(t_n,t_(n−1))² V_(n−1) and the total last variance, trading latest process noise against detector variance. These constructions give corresponding independent Gaussian models when the intervals have nonempty interior. They do not assert distinct choices at a degenerate zero-noise boundary of the model class.

## Independent checks and calibrated drift from several spatial modes

At each time window the closed scalar gradient-field law gives r_q=−B(t)|q|²−A(t)|q|⁴. Taking log Φ gives a two-coefficient linear system for the integrated A,B from two nonzero distinct |q|, not their detailed variation inside the window. Extra modes make this model falsifiable. A common time-dependent multiplicative drift a(t)>0 in gain, with unchanged spatial G_q, adds the intercept log[a(t)/a(s)] to log of the covariance-ratio. With three distinct |q| fit the intercept and the |q|²,|q|⁴ terms separately. An arbitrary time drift specific to each spatial mode is not eliminated. Invariants such as C_(u,r) C_(t,s)=C_(u,s) C_(t,r) for r<s<t<u, positivity of recovered detector variance and nonnegative process-injection variance are additional population consistency checks; passing them is not proof of the full constitutive model.

**Intensity-only counterpart with an extra Gaussian hypothesis.** If the centered complex fields are jointly proper Gaussian (locally, for the selected mode and ensemble), Isserlis/Wick gives Cov(|Y_t|²,|Y_s|²)=|C_(t,s)|². Thus the square root of the time-separated **connected intensity covariance** ratio recovers the positive propagation factor, and half of its logarithm recovers the drift. Conditional independent Poisson counts with a deterministic intensity background preserve cross-covariances up to sensitivity factors, supplying the same formula with the appropriate gain intercept. No claim is made that every nonstationary speckle sequence is proper Gaussian, or that one-point |Y|² averages or arbitrary normalized g₂ curves are equivalent to these connected covariances. A correlated detector artifact or nonzero intensity cumulant can break the argument and needs its own calibration.

All ratios require positive cross signals separated from zero for stable estimators. Small correlation after a long delay, lack of independent shots, dynamical mode mixing, or residual gas/illumination drift can invalidate the proposed readout. No estimated property is ascribed to the cited gel or an actual instrument.

Run `python3 check.py | cmp - replay.txt` for an exact four-frame scalar Gaussian-Markov signal covariance including heteroscedastic detector noise and an exact intensity-covariance ratio check. This calculator is synthetic and no journal tier is asserted.
