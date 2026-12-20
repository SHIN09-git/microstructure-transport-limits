# Identical electrothermal third harmonics do not fix the hotspot peak

Author self-check; passive homogeneous heat equation with leading-order electrical self-heating, not practical safety prediction or an experimental claim. The [thermal harmonic model](../electrothermal-third-fifth-homometry/README.md) shows that the full third harmonic measures spatial power, not phase. Here we realize that distinction on a material observable: the peak temperature increment in steady weak-current operation.

Use A=h−κ∂_x² on a unit periodic one-dimensional conductor, h,κ>0, uniform positive linear TCR, series current, and unknown positive reference resistance density r. At leading order per unit squared current the stationary temperature field is θ=A^(-1)r. Both the mean θ and the variance of θ are fixed by complete third-harmonic spectra, since each Fourier-mode energy is fixed (in one dimension the only degeneracy is ±k). The peak is not. An exact discrete **two-phase** example is already supplied by the 12-site homometric pair: for h=κ=1 and resistance values 1 and 2, stationary peak increments are 593/360 and 607/360, with the same full third harmonic, same mean 4/3, and same sum of squares 117797/5400. The continuous construction next gives an arbitrarily large relative ambiguity in **peak above mean**, not a large ratio of absolute temperatures.

## Bounded positive smooth profiles with large hotspot contrast ambiguity

For clarity choose period 2π so thermal eigenvalues are h+κ k² (change of length only rescales κ). Let M=2^m, b,β>0 with 2β∑_(k=1)^M(h+κ k²)≤ρ b for fixed 0<ρ<1. Take

    r_e(x)=b+2β Re sum_(k=1)^M e_k (h+κ k²) exp(i k x),

where e_k are real signs. Every such profile lies in [b(1−ρ),b(1+ρ)] pointwise, and all have the same Fourier magnitudes, hence the same complete third response and ambient effective series resistance. Their steady temperature deviations are

    θ_e(x)−b/h = 2β Re sum_(k=1)^M e_k exp(i k x).

All-positive e reaches 2β M at x=0. For a contrasting explicit pattern take signs of a Rudin–Shapiro polynomial. Starting P0=Q0=1 and letting
P_(m+1)=P_m+z^(2^m) Q_m, Q_(m+1)=P_m−z^(2^m) Q_m,
all coefficients are ±1, and |P_m|²+|Q_m|²=2M on the unit circle by the parallelogram identity. Then use z P_m(z) for the k=1,...,M sign pattern. Its peak above mean is positive (nonzero mean-zero field) but bounded by 2β sqrt(2M). Hence the peak-above-mean ratio of the indistinguishable pair is at least sqrt(M/2). This does not rely on unknown cross-mode thermal conductivity or an unbounded reference resistance ratio.

At fixed h,κ, maintaining the resistance bound can make β small as M grows; a large ratio alone is not a persistent absolute heating gap. If instead the known thermal screening length varies across the sequence, h≥κ M², set β=ρ b/[2∑(h+κ k²)]. The aligned profile peak-above-mean is at least (ρ/2) times the mean, whereas the low-peak profile excess is at most ρ sqrt(2/M) times the same mean. Thus appreciable **relative** peak error is possible at bounded material contrast in a short-screening model. Neither case extrapolates to an unknown device heat sink or to a finite-drive thermal runaway scenario.

A useful affirmative point: from third-harmonic Fourier powers and known h,κ one can always report the envelope θ_peak≤mean+2∑_(k>0)|rhat_k|/(h+κ k²) with the standard complex Fourier-series coefficient convention. The aligned member attains it in the stated positive-profile class. Without phase information it is an upper bound, not the actual peak. The [local heat phase probes](../electrothermal-two-heat-probes/README.md) are one way to get independent positional information.

Run `python3 check.py | cmp - replay.txt`. Exact discrete rational peak/variance checks and finite Rudin–Shapiro coefficient checks.
