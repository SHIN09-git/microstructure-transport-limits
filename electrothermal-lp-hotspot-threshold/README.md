# Sharp integral-contrast threshold for a thermal hotspot certificate

Author self-check, homogeneous colocated electrothermal model. This generalizes the [pointwise-contrast hotspot bounds](../electrothermal-dimension-hotspot-stability/README.md): an integral contrast characterization can suffice, but there is a sharp critical exponent. It does not characterize thermal safety of an uncalibrated real conductor.

Use the same unit periodic cell in dimension d≥2, A=h−κΔ with h,κ>0, fixed mean heating/readout b>0, mean-zero f=r−b with r≥0, and steady leading thermal fluctuation u=A^(-1)f. One suitably low finite complex third-harmonic reading bounds E=⟨f,A^(-1)f⟩ as in the preceding note. Suppose an independent L^p contrast cap ||f||_p≤R for 1≤p≤∞ is known (refer units to the normalized cell). It is not inferred merely from that one reading.

**Critical conclusion.** The bound E→0 guarantees peak fluctuation →0 uniformly if p>d/2, but fails at and below p=d/2. In fact for p≤d/2 there are positive smooth densities with known common mean and bounded L^p contrast, full mean-subtracted complex electrothermal curves tending uniformly to zero, yet unbounded peak. For d>2 and p>d/2 the sharp modulus order is

    ||u||∞ ≤ C R^[(d−2)/(d+2−2d/p)] E^[(2−d/p)/(d+2−2d/p)].

For d=2 and any p>1 the sharp order remains C sqrt(E[1+log_+(R/sqrt(E))]), with constants depending on p. In particular in d=3 a calibrated **RMS** contrast cap (p=2) suffices, giving a peak bound of order R^(1/2) E^(1/4). These are small-E/R² orders on fixed geometry/thermal parameters and bound the leading temperature per squared current, not finite-drive safety margins or devices subject to unknown current redistribution.

## Upper for p>d/2

The heat semigroup representation A^(-1)=∫_0^∞ exp(−ht) exp(κ t Δ)dt gives ||u||_p≤R/h and hence ||Δu||_p≤2R/κ. For t small, the Gaussian heat kernel and Young's inequality give ||exp(tΔ) Δu||∞≤C t^(−d/(2p))R. Therefore Fourier-collocated smoothing at scale σ has sup error ≤C R σ^a with a=2−d/p>0, by integrating the heat semigroup derivative over 0≤t≤σ². The remaining smoothed sup is ≤C sqrt(E) times sigma^(-(d−2)/2) in d>2 or sqrt(1+log(1/σ)) in d=2 by the same Fourier shell sum as in the pointwise-cap theorem. Balancing the two terms gives exactly the displayed powers (in d=2 set σ^a≈sqrt(E)/R). No assertion about actual microscopic temperatures when thermal parameters are wrong is implied.

## Sharpness and the critical failure

On the unit torus the positive Green kernel of A has the classical singularity |x|^(2−d) for d>2 and log(1/|x|) for d=2 (plus bounded terms, up to constants), as follows directly by integrating the periodic Gaussian heat kernel. For a smooth unit mass bump φ_σ of radius σ let f=m(φ_σ−1). Then ||f||_p≤C m σ^(-d(1−1/p)), E is comparable to m² L(σ), and maximum u is at least c m L(σ), where L=σ^(2−d) or log(1/σ), respectively. Take m≈R σ^(d(1−1/p)) for p>d/2 and eliminate σ; this reaches the displayed modulus orders (including log in d=2). For d>2 and p<d/2, choose m=σ^β with max{d(1−1/p),(d−2)/2}<β<d−2. Then cap holds, E→0 and m L→∞. In d=2 and p=1, take m=log(1/σ)^(-β), with 1/2<β<1.

For the remaining d>2 critical p=d/2, use a smooth nonnegative source approximating

    g_σ(x)=log(1/σ)^(-1/p) |x|^(−2) times 1_{σ<|x|<r0},

with fixed small r0, slightly smoothed cutoffs preserving a subannulus. Subtract its mean and add the prescribed b to obtain r≥0 for small σ: its mean contribution tends to zero. The L^p norm of g_σ is O(1) because p=d/2 converts the p-th power radial integral to a logarithm. Its Green potential at the center is ≥c log(1/σ)^(1−1/p), unbounded. In contrast let q=2d/(d+2)<p. The L^q norm of g_σ is O(log(1/σ)^(-1/p)) since the corresponding radial integral now converges. By standard H¹ Sobolev duality, E^(1/2)=||A^(-1/2) f||_2≤C ||f||_q→0. All positive-background and fixed-mean controls can be retained by uniform rescaling to any specified R>0. For every example with E→0 one has sup_ω |F(iω)|≤E by positivity of the thermal eigenmode energies, proving the all-band robustness limitation.

This is a sharp conditional statement about the thermal-source regularity needed for local safety *certificates*, not a finding about patient/exposure levels or physically realizable arbitrarily concentrated current. Gate validity includes known thermal coefficients, absence of nonlinear runaway, colocated source/readout, and the independently justified spatial contrast prior.

Run `python3 check.py | cmp - replay.txt` to verify the algebraic exponent balances in representative dimensions; analytic proofs above supply the continuum constructions.
