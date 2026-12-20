# The mixed linear/nonlinear drag cutoff at checkerboard point contacts

Author-checked fixed-flux variational law, not independently reviewed or a material test. A cubic velocity dissipation represents the power of Forchheimer-type drag in the [Darcy–Forchheimer law](https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/darcyforchheimer-gravity-currents-in-porous-media/2EC7B8DBE1EB871C9B68A7FC9522EEE5). No convective inertia or fitted coefficient is derived here. The distinction between pure powers was obtained in [the separate pure-power corner model](https://github.com/SHIN09-git/microstructure-transport-limits/blob/2700bf10f18a8f35ac92728404b28d7b2a8340c7/power-law-corner-drag/README.md).

On the unrounded periodic checkerboard and at fixed unit in-plane flux, use stream functions u with affine increments (0,1). Let E be the two odd squares. For fixed p>2 set

    F_(α,β) = inf_u [∫ |D²u|² + α∫_E |∇u|² + β∫_E |∇u|^p].

When α→∞ and β/α→0, define

    L_eff = min{ (log α)/2,  log(α/β)/(p−2) },

with the second term infinite if β=0. Then

    F_(α,β) ∼ (π/4) α/L_eff.

When β=α^γ, γ<1, this retains the linear-drag coefficient exactly when γ≤1−(p−2)/2, and above this exponent threshold changes the coefficient even though β/α still vanishes. In particular at p=3, the threshold is γ=1/2. This describes **leading exponent regimes**, not a sharp finite-α equality at β=√α. If β/α→b∈(0,∞), then F/α converges to the strictly positive matching-vertex E-square minimum of ∫(|∇u|²+b|∇u|^p); if β/α→∞, F/β tends to the pure-p matching-vertex minimum. The model is expressed in dissipation at fixed flux, not a linear permeability.

## Upper logarithmic bound

The four lifted checkerboard corner jumps have minimum squared sum one, attained by selecting the two E-square means a half unit apart. Use the radial-logarithmic test of the [linear checkerboard proof](https://github.com/SHIN09-git/microstructure-transport-limits/blob/c4a76125a2bcd8dc1ac05a82dbadc5a95276dbfb/logarithmic-brinkman-checkerboard/README.md) with inner radius δ = exp(−L_eff) L_eff. Assign the mean of the two neighboring constants inside the corner core and taper the outer interpolation smoothly. The quadratic drag gives (π/4+o(1))α/L_eff because log(R/δ)~L_eff. The viscous cost O(δ⁻²) is O(α/L_eff²). For the p term, the radial E-sector gradient is bounded by C/(r L_eff), so β∫_E |∇u|^p ≤ C β δ^(2−p)/L_eff^p. By the definition of L_eff this is o(α/L_eff). The angular interpolation can be chosen flat in angle at the E sector sides, matching first derivatives; its Hessian cost is included in the same viscous estimate.

## Lower logarithmic bound

Near-minimizers have energy O(α/L_eff), so their outer E-sector averages are within O(L_eff^(-1/2)) of the E-square means (fixed-arc trace and square Poincaré). Choose inner radius r₀=exp(−L_eff).

* If r₀=α^(-1/2), the local mean-gradient estimate from the linear proof bounds ∫_(B_2r₀) |∇u|² by the E gradient energy there plus r₀² times Hessian energy, namely O(1/L_eff). Hence the two E-sector means on the inner circle differ by o(1).
* Otherwise r₀=(β/α)^(1/(p−2)). On each E sector of the rescaled disc of radius 2 centered at the corner, the p-gradient energy is at most C r₀^(p−2) α/(β L_eff)=C/L_eff. Because p>2, sector Morrey bounds the variation from the common actual vertex value by O(L_eff^(-1/p)). The vertex value is well defined since the original u is H²; this forces the two inner sector means together. One does not need a small H² bound on the entire larger disc in this regime.

The sectorwise radial Cauchy–Schwarz estimate for the quadratic term now gives (π/4)(Δ+o(1))²/log(R/r₀) per corner, before the α factor. Logarithmic length is asymptotic to L_eff and the four-jump squared sum is at least one. The remaining energy terms are nonnegative. This proves the matching lower coefficient.

## Nonvanishing β/α and flux amplitude

When β/α is bounded below away from zero, p>2 bounds the E-square restrictions in W^{1,p} modulo constants at the corresponding normalized energy scale. The vertex continuity survives by Morrey compactness; normalized lower semicontinuity gives the two-square matching-vertex lower bounds. To recover them, use the same smooth approximation constant near the matching vertices and smooth extension into complementary squares proved for the pure-p case, at fixed finite viscous energy before taking the strong-drag limit. The normalized quadratic term vanishes when β/α→∞.

For flux t, homogeneity gives F_(α,β)(t)=t² F_(α,β|t|^(p−2))(1). Thus in this model changing flux alters the effective nonlinear-to-linear coefficient before the logarithmic cutoff is evaluated. No competing geometry or rounding limit is included here.

Run `python3 check.py | cmp - replay.txt`. It checks the competing scale exponents and several coefficients in exact rational arithmetic. It is not an inertial-flow simulation.
