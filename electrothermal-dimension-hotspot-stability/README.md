# What one electrothermal energy reading can certify about hotspots

Author self-check. This is an ideal homogeneous **thermal** operator with calibrated colocated heating and resistance-like readout, not a claim that arbitrary 2D/3D electrical composites carry uniform local current or that a material is safe at a specified drive. The [phase-only hotspot ambiguity](../electrothermal-hotspot-ambiguity/README.md) established exact equal-spectrum examples. Here the aim is a sharp peak bound from one energy scalar, and a dimension-specific failure if local contrast is not bounded.

Use the unit d-dimensional periodic cell and A=h−κΔ with h,κ,C>0. Let positive heating/readout density r have known mean b, f=r−b, and u=A^(-1)f be the **mean-subtracted leading temperature rise per squared unit drive**. The actual leading rise is b/h+u; the known baseline DC mode is explicitly removed. Normalized complex 3ω response after mean subtraction is F(iω)=⟨f,(A+2 i Cω)^(-1)f⟩. Translation invariance and known constant sensitivity are required to interpret this as colocation; unknown electrical field redistribution is not modeled.

Define E=F(0)=h||u||²_2+κ||grad u||²_2. The minimum nonzero-mode eigenvalue λ_* = h+4π²κ gives the simple one-reading certificate

    Re F(iω) ≤ E ≤ [1+(2Cω/λ_*)²] Re F(iω),

by summing nonnegative modal energies. A calibrated absolute error ε in that real reading is propagated outward (and E≥0). No inverse phase reconstruction is needed.

## Sharp upper bounds when local contrast is bounded

For d=1, no pointwise contrast bound is needed:

    ||u||_∞ ≤ sqrt(E) [sum_(k∈Z, k≠0) (h+4π²κ k²)^(-1)]^(1/2).

For dimensions ≥2 assume an independent contrast cap ||f||∞≤R. As E/R²→0, the following orders are optimal (fixed torus and positive thermal parameters):

    d=2:   ||u||∞ ≤ C0 sqrt(E [1+log_+(R/sqrt(E))]),
    d≥3:   ||u||∞ ≤ C0 R^((d−2)/(d+2)) E^(2/(d+2)).

Constants may depend on h,κ,d and the normalized cell. Use the smaller of these and the trivial R/h from the maximum principle. These bound the signed peak above mean and the absolute fluctuation, not a full temperature field.

**Proof of upper bound.** In 1D Fourier Cauchy–Schwarz directly gives the convergent weighted trace bound. In higher dimension apply heat-semigroup smoothing at spatial scale ℓ≤1/2. Because h u−κΔu=f and ||u||∞≤R/h, ||Δu||∞≤2R/κ. Heat-semigroup contraction then gives ||u−exp(ℓ²Δ)u||∞≤2R ℓ²/κ. The smoothed part is bounded, by Fourier Cauchy–Schwarz, by sqrt(E) times the square root of sum_(k≠0) exp(−8π²ℓ²|k|²)/(h+4π²κ|k|²). Shell summation bounds this by C sqrt(1+log(1/ℓ)) in 2D and C ℓ^(-(d−2)/2) in d≥3. For 2D choose ℓ²≈sqrt(E)/R to make the smoothing error no larger than sqrt(E); for d>2 balance Rℓ² with sqrt(E) ℓ^(-(d−2)/2). In both cases the small-ratio regime makes the scale admissible.

**Proof of rate sharpness.** The periodic screened Green kernel near zero has positive singular part comparable to L(σ)=log(1/σ) in d=2, and L(σ)=σ^(2−d) in d>2. This follows from its heat-kernel representation ∫_0^∞ e^(-ht) p_(κt)(x)dt: the near periodic image integrates the Euclidean heat kernel, and all other contributions are bounded on a small ball. Let φ_σ be a smooth nonnegative unit-mass bump at scale σ, and take f=m(φ_σ−1). Then E is comparable to m² L(σ) and peak above mean at least c m L(σ), using that kernel near the bump (the subtracted mean contributes only a bounded constant). Choosing m=c R σ^d with small fixed c obeys the contrast bound and keeps r≥0 for any fixed b>0 and sufficiently small σ. Eliminating σ gives the stated rate, including the logarithm in d=2. In 1D a small-amplitude fixed sinusoid already attains sqrt(E) order. Thus full phase alignment is not needed for an adversarial peak on bounded-contrast classes.

## Without contrast control: even close whole curves may hide arbitrarily high peaks

For the same bump family in d≥2, instead let m=L(σ)^(-q), where 1/2<q<1. The density b+m(φ_σ−1) remains positive and has fixed mean b, but its contrast grows without bound. Then E→0 while u at the bump grows at least c L(σ)^(1−q)→∞. Across **all physical frequency readings**, |F(iω)|≤E, so these full third responses tend uniformly to those of the constant background while the normalized hotspot is unbounded. This is not a prediction that real temperatures diverge at a fixed finite drive: weak-response amplitudes may need to shrink to remain in the linear thermal regime, and actual resistance contrast is central to applying a bound.

Run `python3 check.py | cmp - replay.txt`. The checker verifies the one-read energy sandwich and one-dimensional trace relation on an exact finite spectral example; higher-dimensional assertions are the analytic continuum bounds above.
