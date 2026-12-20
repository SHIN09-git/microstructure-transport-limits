# Exact uniqueness below the doubling threshold can be effectively invisible

Author self-check; ideal slab/sphere parallel diffusion, no laboratory or noise-calibration claim. The [sharp geometry gauge bounds](../bounded-diffusion-slab-fraction-gauge/README.md) show exact uniqueness when the known diffusion-length window is less than a factor two. The [two-reading positive-result note](../bounded-diffusion-two-reading-shape-fraction/README.md) derives what exact area, high-frequency curvature constant, and volume constrain. Below, near the threshold, a positive fixed-size shape ambiguity can hide behind an O(gap) spectral error even when **all three summaries are known exactly**.

Normalize the lower length to a, set b/a=w∈[3/2,2), and consider weighted total area A>0 with known common D. Model P consists only of spheres at length b=a w. Model M has slab fraction f=2−3/w at length a and sphere fraction 1−f=3/w−1 at length a(3−w). All these lengths lie in [a,b]. The scalar invariants of both are

    total weighted area A,
    B=A/(aw),
    volume V=A a w/3.

For M this follows from (1−f)/(3−w)=1/w and f+(1−f)(3−w)/3=w/3. As w↗2 the distinct slab fraction f tends to 1/2. The two models are exactly identical only at w=2, where they become the [original plane/sphere alias](../bounded-diffusion-geometry-equivalence/README.md). For every w<2, the support-based uniqueness result applies to the full exact ideal data.

**Quantitative result.** Set δ=2−w. Across the entire positive imaginary frequency axis the difference in complex admittance is O(A δ/a), uniformly for the fixed w-family. A fixed nonzero dimensionless frequency detects a discrepancy of order A δ/a as δ↓0, so this family has genuinely linear visibility in distance from the doubling threshold, yet retains order-one geometry differences.

## Why the all-frequency error is uniformly small

Write z=a sqrt(s) and scale the difference of admittances by a/A. It is

    H(w,z)=z [ f F1(z)+(1−f)F3((3−w)z)−F3(w z) ],
    F1=tanh,  F3=coth−1/(argument).

It vanishes identically at w=2. For |arg z|≤π/4, H and its w derivative are analytic in a uniform neighborhood of z=0; the coefficient of z² is zero for all w by matched volume, and odd powers vanish by parity. Thus |∂_w H|≤C |z|⁴ on a sufficiently small disk. At large |z| all algebraic terms (constant after multiplying z, and z itself) cancel exactly by area and inverse moment, and the remaining tanh/coth terms have exponential tails. Their arguments have scales ≥1 with bounded derivatives in w, so differentiation gives |∂_w H|≤C (|z|+|z|²) exp(−2 Re z) uniformly for sufficiently large |z|. On the intervening compact part of the sector the functions and derivatives are bounded (there are no imaginary-axis kernel poles in this closed sector outside zero). The mean-value integral from w to 2 gives the all-frequency bound and both endpoint envelopes.

For the matching order at a fixed frequency, the coefficient of z⁴ in H is

    −f/3 − (1−f)(3−w)^3/45 + w^3/45.

Its derivative at w=2 is 1/15, so ∂_w H(2,z) is nonzero at sufficiently small fixed z on the physical first-quadrant frequency ray. Exact analytic expansions then give |H(2−δ,z)|≥c(z)δ for small δ. This does not propose exponentially drifting concentrations or actual experiment design.

Consequently, for deterministic complex-admittance tolerance at least half the uniform pair separation, two entire spectra can share a data transcript despite near-half slab fractions. The example gives no lower error floor at a **fixed** size window strictly below doubling as ε→0; it refutes a uniform noisy recovery estimate across windows approaching the threshold without a conditioning penalty. It also does not address positive local charge-transfer, nonlinear measurements or separately known shape. Run `python3 check.py | cmp - replay.txt` for exact three-summary values and a synthetic band consistency check.
