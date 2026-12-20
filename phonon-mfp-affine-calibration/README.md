# Which affine instrument calibrations are identifiable from a transient-grating spectrum?

Research draft, author self-checked; no independent review or experimental data. We use the normalized weakly quasiballistic kernel of [Maznev, Johnson and Nelson](https://doi.org/10.1103/PhysRevB.84.195206). This does not apply if the instrumental offset or gain varies with wavenumber, or if zero mean free path is excluded by the material model. The possible atom at zero below is a mathematical gauge, not a claim about physical phonons.

Write Fμ(p) = ∫ 3∫₀¹ t²/(1+pΛ²t²) dt μ(dΛ), where μ is a probability on [0,1], and Y(p)=b+aFμ(p), with positive gain a. The data occupy any fixed positive interval of nonzero length.

## Exact gauge, and failure without a uniform cutoff

Two records agree exactly if and only if their values b+a and their finite measures aμ restricted to (0,1] agree. Indeed, analyticity extends the identity to p=0 and all derivatives there. The derivatives give the moments of order n≥1 of aμ under the pushforward Λ↦Λ². Multiply the difference of the scaled pushforwards by x: it has all polynomial integrals zero. Density of polynomials on [0,1] gives zero signed measure, hence the original difference is supported at x=0. The converse follows from S(0)=1.

In particular, without an atom at zero, uniqueness includes gain and offset. But absence of the exact atom is not a uniform prior. Fix θ strictly between 0 and 1, μ=δ₁, a=1,b=0. Use μ′=(1−θ)δ₁+θδ_h, a′=1/(1−θ), b′=−θ/(1−θ). The entire difference on 0≤p≤P is bounded in magnitude by 3Pθ h²/[5(1−θ)], using 1−S(sqrt(p)h)≤3ph²/5. Meanwhile the gains and offsets differ by fixed constants independently of h. The same lack of uniform stability persists for atom-free densities with no fixed concentration bound: replace δ₁ by any fixed density and δ_h by a normalized bump supported in [h,2h]. This does not contradict calibration from uniform-error data on the **whole** positive axis: for atom-free μ, its high-frequency limit is b and its zero-frequency limit is b+a.

## Hölder calibration with a known strictly positive minimum path

Suppose supports lie in [ℓ,1], ℓ>0 fixed, and gains and offsets have fixed finite upper magnitude bounds. Observations on the fixed band with uniform error ε determine b and a up to C ε^ν, for some ν>0 depending on ℓ and the band. We do not assert the exponent is optimal or uniformly positive as ℓ tends to zero.

To see this for b+a, work in complex p. The curve is analytic and uniformly bounded in any fixed neighborhood of the compact positive segment joining 0 to the measured band, small enough to avoid the cut (−∞,−1]. For b, work instead in z=1/sqrt(p), since for positive z,
   
    S(Λ/z)=3z²/Λ²−3πz³/(2Λ³)+3z³ arctan(z/Λ)/Λ³.

Take the analytic arctangent that is zero at z=0 on the slit plane excluding the imaginary rays starting at ±iΛ. For Λ≥ℓ this formula is jointly uniformly bounded on a fixed compact complex tube around the real z segment joining 0 to the transformed measurement interval, inside |Im z|<ℓ. At 0 it vanishes. In either variable choose a smooth bounded domain containing the segment and slit it along a smaller closed measured subinterval. The difference of the two candidate analytic curves is uniformly bounded on the exterior boundary and at most 2ε on both banks of the slit. Harmonic measure of the slit at the target 0 is strictly positive by the maximum principle, and the two-constants theorem on the log modulus gives the claimed power. Combining the two estimates gives the gain. If a is also bounded below, normalizing the data incurs at most a constant times ε^ν; the logarithmic distribution resolution from the normalized problem then keeps its original order. A cutoff does not change the interior packet lower constructions.

A directly observed finite upper wavenumber endpoint instead has a simple bias bound: if μ admits density bounded by L, then Fμ(P)≤min(1,2sqrt(3)L/sqrt(P)), by integrating min(1,3/(PΛ²)) over the positive half line. If μ is separated from zero, Fμ(P)≤min(1,3/(Pℓ²)). These are one-sided offset biases for a>0, not a rate for extrapolating from a fixed band. No assumption is made about the number of actual grating experiments.