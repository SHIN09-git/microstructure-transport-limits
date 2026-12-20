# A calibrated carrier-selective resistance breaks the mixed-conductor ambiguity

Author-checked research note; not peer reviewed. In the same restricted two-rail circuit as the [symmetric](../symmetric-miec-contact-identifiability/README.md) and [asymmetric](../asymmetric-miec-isospectral-compensation/README.md) identifiability notes, add a known real series resistance h to just the ionic rail at one electrode. Measure h=0 and two distinct positive settings h₁,h₂ on the same sample without changing its other parameters. The added element is an ideal calibrated **carrier-selective** control, not an ordinary series resistor after the rails have joined and not a claim that practical selective contacts are ideal.

With two known distinct thicknesses and invariant underlying contacts, these settings identify both labeled partial conductivities, all four partial contact resistances and chemical capacitance. The reconstruction uses the quasi-static and high-frequency limits and one low-frequency slope; there is no exponentially small through-slab coefficient in it. The claim includes the earlier resistive blind manifold and the asymmetric dispersive isospectral family.

### DC gives the labeled carrier rails

At s=0, the inter-rail chemical capacitors are open. The two full rail resistances are Tᵢ=L/σᵢ+Rᵢ,L+Rᵢ,R and Tₑ=L/σₑ+Rₑ,L+Rₑ,R. The measured resistance is W(h)=(Tᵢ+h)Tₑ/(Tᵢ+Tₑ+h). Put Q=Tᵢ+Tₑ. The two differences obey

    h/[W(h)−W(0)] = Q²/Tₑ² + (Q/Tₑ²) h.

The two known h values recover a line; its intercept divided by its slope gives Q, and slope Q/Tₑ² gives Tₑ>0. Thus at each thickness both labeled total rail resistances are recovered. Two thickness slopes give 1/σᵢ and 1/σₑ, and their intercepts give the sum of both contacts separately on each rail. This works even if the h=0 spectrum shows no chemical dispersion.

### High frequency isolates the changed contact pair

At high s the two rail potentials are shorted in the bulk (in this electroneutral model), so the intercept is L/S plus the two parallel contact equivalents. The change with h is entirely the change of the controlled pair. The identical two-setting formula, now applied to the high-frequency intercept differences, gives its original Rᵢ,L,Rₑ,L. Subtraction from the DC rail intercepts gives Rᵢ,R,Rₑ,R. These direct identifications do not require symmetric contacts. The mathematical s→∞ is a model limit: in a real experiment dielectric/electrode modes may invalidate the reduced circuit before this limit, in which case a separate contact-calibration experiment is required.

### Recover chemical capacitance without the blind mode

At least one of the settings has nonzero relative-rail forcing b, since changing h changes the controlled contact split strictly, while the bulk fraction t is invariant. For this setting use the positive real s=0 boundary-value solution v₀ with unit terminal current. For s>0 the relative potential minimizes the functional

    ∫₀ᴸ [A(v′)²+s c v²] dx + v(0)²/Q_L + v(L)²/Q_R
       − 2 bᵀ(v(0),v(L)).

The excess electrical response pairs the solution endpoints with b. Differentiating its minimized quadratic energy (or using resolvent differentiation) gives Z′(0)=−c∫ v₀² dx. This factor is strictly nonzero when b≠0; v₀ is affine and determined by the already recovered contacts and bulk coefficients. Therefore c is identified by the limiting imaginary slope along s=iω, after a calibrated absolute electrical reading. The high- and low-frequency limits here belong to this circuit, not to all electrochemical cells.

### Test design limits

A series resistor shared by both carriers simply adds h to the full electrical impedance and cannot produce this identification. Likewise changes in contact preparation or chemical state across h settings would invalidate the invariance premise. Practical selective boundary concepts are reviewed in [Bumberger, Nenning and Fleig](https://doi.org/10.1039/D4CP00975D); this note neither designs a selective interface nor verifies the intervention on a real cell.

Replay: python3 check.py | cmp - replay.txt. The arithmetic test starts from the symmetric blind example and verifies the exact DC and high-contact reconstruction identities.
