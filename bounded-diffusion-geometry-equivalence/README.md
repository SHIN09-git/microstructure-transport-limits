# Exact geometry ambiguity in parallel bounded-diffusion impedance

Author-checked theoretical research note; not experiment/peer review/priority. Scope: independent slab, radially fed cylinder or sphere diffusion channels in **parallel** with the same imposed small boundary concentration (known conversion from electrical potential); linear Fick diffusion, no interfacial charge-transfer rate, electrical capacitive shelf, external current-distribution nonuniformity or coupling between particles. Steps and impedance share the same small-signal transfer. The three individual kernels and parallel area weighting are established in [Song–Bazant, JES](https://doi.org/10.1149/2.023301jes), [Table I](https://web.mit.edu/bazant/www/papers/pdf/Song_2012_impedance.pdf#page=4). Their paper's discussion suggests size/shape imaging; [Song–Bazant, PRL 2018](https://doi.org/10.1103/PhysRevLett.120.116001) develops numerical diffusion-time inversion. Here the question is whether geometry is identifiable in an unrestricted mixture of these ideal channel types, even with the entire exact curve.

## Exact mixed-geometry alias at fixed diffusivity, area and volume

Let x=sqrt(s) be the principal root and τ=R/sqrt(D), where R is sphere/cylinder radius or slab active half-thickness, and D is its diffusivity. Scale the concentration-to-flux admittance by common known thermodynamic/electrical factors. Per active area the three channel admittances, from the radial or planar Dirichlet diffusion solution, are sqrt(D) x times

    sphere: F3(t)=coth(t)−1/t,
    cylinder: F2(t)=I1(t)/I0(t),
    slab: F1(t)=tanh(t),       t=τ x.

The opposite slab face is impermeable or the slab is a symmetric double-fed slab (R is the half-thickness); cylinder end caps are inactive. Define positive compactly supported measures ν_j in τ by weighting each active surface area by sqrt(D). The common support is away from zero and infinity. The normalized total Y(s)=x * sum_j ∫Fj(τx)dν_j. The identity

    tanh(t)+[coth(t)−1/t] = 2[coth(2t)−1/(2t)]

is exact. One ideal finite realization at a single fixed D: two small spheres of radius R (combined active area 8π R²) and a double-fed slab of half-thickness R (each face area 4π R²), versus one sphere of radius 2R. The two electrodes have identical active area 16π R² and identical active volume 32π R³/3. Nevertheless their geometric channels are genuinely different (half the active area on planar faces versus all spherical), and all their diffusion admittances agree exactly. This is not a large-frequency or approximate equivalence, a mixture of transfer **impedances** instead of admittances, or a claim about a full cell with extra kinetics.

## Complete equivalence within the stated ideal family

Let D2 push a measure forward by τ↦2τ. The transfer depends only on ν_2 and

    η = ν_3 + 2 D2 ν_1 − ν_1.

The signed η really is identifiable, as is ν_2; there are no additional ideal spectral ambiguities in those effective measures. At common known D, total active area is (ν_2(total)+η(total))/sqrt(D), and total active volume is ∫τ dν_2/2 + ∫τ dη/3. These are already fixed by the effective measures and so cannot resolve its slab/sphere fibers.

**Cylinder separation.** For large positive x, the classical Bessel asymptotic ([NIST DLMF §10.40](https://dlmf.nist.gov/10.40)) gives I1(t)/I0(t)=1−sum_(k≥1) a_k t^(-k) as an asymptotic series to any fixed order. The Riccati equation g'=1−g²−g/t gives a1=1/2, 2a_(k+1)=(k−1)a_k+sum_(i=1)^k a_i a_(k+1−i); all are strictly positive by induction. Fixed compact τ support makes each fixed-order expansion uniform. The slab and sphere kernels have no algebraic terms at orders t^(-k) for k≥2. Therefore the coefficient of x^(1−k) in the full Y determines ∫τ^(-k)dν_2 for every k≥2. This identifies ν_2: multiply by τ^(-2) and push forward by 1/τ; then all polynomial moments including the zeroth are known on a compact interval away from zero.

**Effective sphere inversion.** Subtract the recovered cylinder transfer. The remainder Y_η=x∫[coth(τ x)−1/(τ x)]dη provides A=∫dη and B=∫τ^(-1)dη as the coefficient of x and the negative constant term for x→+∞. With z=2x, subtract these two terms and divide by z; the result is H(z)=∑_(m≥1) Lη(mz), where Lη is the Laplace transform of η. Classical divisor Möbius inversion gives Lη(z)=∑_(m≥1) μ_arith(m) H(mz): the double series is absolutely convergent because τ has a positive lower bound and total variation is finite, and ∑_(d|m) μ_arith(d)=1 for m=1 and zero otherwise. Uniqueness of the Laplace transform on compact supports now identifies η. The argument uses exact transfer on positive real s, or exact complex spectral values on any positive-frequency interval by analyticity off the negative-axis diffusion spectrum; it does not stably continue noisy band data.

## Limits and related observations

Without separate radius/diffusivity metrology, the ideal transfer uses area-weighted sqrt(D) at diffusion lengths τ, not a labeled joint size/diffusivity distribution. Even with pure sphere type, known total active volume equals ∫τ dν_3/3 and is already in the low-frequency slope. Known common D and total area do not remove the mixed-geometry alias above. An independent shape-sensitive view, or an experiment prescribing a different local boundary control, is needed before interpreting fitted time distributions as geometry. For a distinct pure-sphere observation, let ν_A=(3/5)δ2+(2/5)δ4 and ν_B=(1/10)δ1+(9/10)δ3. These agree in mass, ∫τ dν, and ∫1/τ dν, so their entire algebraic expansions at high frequencies agree; differences there are exponentially small in Re sqrt(s), not identically zero. Their low-s second-order coefficients differ, since ∫τ³ d(ν_A−ν_B)=6. These are ideal conditional information limits, not statements against the useful experimentally regularized inverse problems in the cited papers.

Run `python3 check.py | cmp - replay.txt`. Checks exact algebraic identity through rational exponential substitution, physical area/volume matching, cylinder sign recurrence, and the pure-sphere rational moment example.
