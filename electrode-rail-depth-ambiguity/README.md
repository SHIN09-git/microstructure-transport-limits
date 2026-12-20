# Equal full electrode impedance can hide different depth conductivities

Author-checked identifiability theorem for a one-dimensional two-rail transmission line, not independently reviewed or an electrochemical experiment. [Regent et al. (2026)](https://doi.org/10.1149/1945-7111/aea4fc) use a full-insertion transmission line and compare effective electrode tortuosity with micro-CT and blocking EIS. [Through-plane electrode heterogeneity work](https://doi.org/10.1149/1945-7111/adf35d) identifies practical limitations in reducing a heterogeneous electrode to a few bulk parameters. Our conclusion is about depth **profiles** in the stated special line model, not a criticism of measured effective-tortuosity values or of a full chemistry-specific fit.

Even if the through-thickness series resistances of **both** rails are independently known, the full ordinary one-port spectrum need not determine monotone positive conductivities through the depth. There are two profiles with identical endpoints, identical rail totals and first resistance moments, a known common total resistivity profile and identical interfacial admittance, which produce exactly the same usual cross-rail impedance at all frequencies. They are not related by rail exchange plus geometric reversal. One additional ideal terminal configuration (pure electronic current across the sample, ionic current blocked at both ends) uniquely determines both rail resistivities in the resistance-depth coordinate under the same model. This is an exact inverse result, not a noise stability or cell-access claim.

## Model

Write z for physical depth, r_i(z),r_e(z)>0 for ionic and electronic resistivities in the line, and give the interfacial shunt a positive conductance y_q(z) for a real positive spectral parameter. Let R=r_i+r_e and define resistance depth t=∫_0^z R(ζ)dζ, 0<t<T, and θ(t)=r_e/R. Assume the shunt is separable in this coordinate: y_q(z)=R(z) q, where q is known. For example, a blocking distributed capacitance c(z) proportional to R gives q equal to Laplace frequency times the constant of proportionality. More generally q can be a common calibrated shunt function of physical frequency, not an arbitrary unknown local insertion model. Assume no additional unknown terminal impedance. If R(z) is known, t is a known physical coordinate; when it is not known, identifiability is only in t.

For unit total current through the line, p(t) denotes the ionic rail current, so electronic current is 1−p. Current conservation fixes the transfer across the shunt by p'. Thomson's principle minimizes the real-positive dissipation

    ∫_0^T [r_i p² + r_e(1−p)² + (d p/dz)²/y_q] dz
      = ∫_0^T [(p−θ)² + θ(1−θ) + (p')²/q] dt.

The minimum equals the driving-point impedance for the prescribed terminal current pattern; the variational equation gives the usual rail voltages and shunt relation. Positive real q is used for the variational proof. Equality for all positive q extends by analyticity to the impedance spectra of a common passive time law wherever defined, including the blocking law at nonzero harmonic frequencies.

## The two spectra

Let p(0)=b_0, p(T)=b_T and ℓ the linear interpolation of these endpoint ionic currents. Write p=ℓ+v with v zero at both ends, and decompose d=θ−ℓ in the orthonormal basis sin(nπt/T) normalized in L²(0,T). Denote its coefficients by d_n and Dirichlet Laplacian eigenvalues by λ_n=(nπ/T)². Minimization of each scalar coefficient, and orthogonality of ℓ' against v', give

    Z_ℓ(q)=(b_T−b_0)²/(qT)+∫θ(1−θ) + ∑_{n≥1} [λ_n/(λ_n+q)] |θ_n−ℓ_n|².

For ordinary cross-rail current, ionic current enters at the separator face and converts to electronic current exiting at the collector; b_0=1,b_T=0 and ℓ=1−t/T. For the added pattern, both ends carry electronic current and no ionic current, hence ℓ=0. Physically this extra circuit would need electronic access at both ends with the indicated ionic blocking; it is not assumed available in an ordinary sealed two-terminal cell.

## Exact monotone ambiguity, not just reversing the sample

Take T=1 and θ_0=3/4−t/2. Then θ_0−ℓ is antisymmetric around t=1/2. Set a=b=1/200 and

    h(t)=sin(πt)−3 sin(3πt),
    θ_±(t)=θ_0(t)+b sin(5πt) ± a h(t).

Both profiles share endpoints and strictly decrease (the derivative perturbation is bounded by π(5b+10a)<1/2). Their values lie in [1/4,3/4]. The ordinary spectrum depends only on the squares of the sine coefficients of θ−ℓ; changing the signs of the first and third odd modes leaves them unchanged. Also ∫θ(1−θ) is unchanged: its cross terms with h vanish by parity for 1−2θ_0 and by sine orthogonality for the fifth mode. The changes in ∫θ and ∫tθ vanish because h has mean zero and is symmetric. Thus both ∫r_i dz and ∫r_e dz, as well as their first resistance-depth moments, agree exactly; choose R constant to make these physical-depth moments as well. The shunt and R are common known functions in this example. Rail exchange plus reversal would flip the common fifth mode along with h, not preserve it. The profiles are conductivity-monotone on each rail as well, since these two conductivities are reciprocals of the positive affine-in-θ resistivities with R fixed constant.

The same construction lets one match any fixed finite list of linear moments of θ if desired: choose a nonzero finite linear combination of symmetric odd modes in the kernel of those finitely many linear readouts, reserve a disjoint common odd mode, and reduce amplitudes to keep positivity and monotonicity. This does not assert that experimentally measured nonlinear spatial observables match.

## What the extra terminal condition supplies

Subtract the electronic-only spectrum Z_0 from Z_ℓ. Subtract the two known contributions (b_T−b_0)²/(qT) and ∑λ_n ℓ_n²/(λ_n+q). What remains is the signed series

    −2∑_{n≥1} [λ_n/(λ_n+q)] θ_n ℓ_n.

Every sine coefficient of the ordinary linear ℓ is nonzero (its unnormalized projection is T/(nπ)). The meromorphic series converges locally away from its negative simple poles by Cauchy–Schwarz on the Fourier coefficients; its residues at q=−λ_n determine all the signed θ_n. Ideal full spectra with known T and nonconstant calibrated q therefore remove the ambiguity. This is noiseless analytic continuation from exact data, not a promised procedure with finitely many noisy impedances. Separate direct knowledge of one rail would likewise constrain the ambiguity differently; the theorem should not be read as nonidentifiability in an experiment where that information was actually measured.

Run `python3 check.py | cmp - replay.txt`. Exact rational checks verify the sign ambiguity, lift-symmetry distinction and slope margin; illustrative Fourier truncations at four positive q values show the distinguishing alternative terminal trace. The algebraic formulas, not the truncations, establish equality and uniqueness.
