# Exact logarithmic noise exponent for isotropic contrast extrapolation

Author-checked research note; not peer reviewed. This closes the exponent gap between the preliminary bounds in [finite-band contrast extrapolation](../isotropic-viscoelastic-finite-band-contrast-extrapolation/README.md) for the same calibrated two-dimensional isotropic two-phase scalar model, in coated-disk/laminate closure. It uses the classical two-constants principle and condenser potential theory, not a prescribed experimental rheometer.

We observe the normalized M(x)=∫₀¹θ(v)/(1−xv²) dv, 0≤θ≤1, ∫θ=f with f∈(0,1), over 0≤x≤b under deterministic uniform absolute error η; want x*>b, x*<1. Put

    w(x)=(1−sqrt(1−x))/(1+sqrt(1−x)),
    K=[0,w(b)],     w*=w(x*).

Let ω*=ω(w*,K,unit disk\K) be the harmonic measure of the **whole slit K** as boundary component, equal to 1 on its two sides and to 0 on the circle. Then the minimax target error has exact logarithmic exponent ω*:

    log(error)/log(η) → ω* as η↓0.

Equivalently for every δ>0 the upper and lower rates with exponents ω*−δ and ω*+δ bracket the minimax error up to constants for small noise. No two-sided assertion up to constant factors exactly at exponent ω* is made. This is normalized contrast extrapolation, not continuation across unknown or uncalibrated thermomechanical types.

### Upper: disk continuation

Under x=4w/(1+w)² the normalized analytic difference is

    H(w)=ΔM(x(w))/(1+w)²
        = ∫₀¹ Δθ(v)/[1−2(2v²−1)w+w²] dv.

It is analytic in the unit disk and bounded by C/(1−r)² on every |w|≤r<1. Compatible profiles have |H|≤Cη on K. Apply the two-constants bound to log|H| in the radius-r disk slit along K, and let r↑1. The slit harmonic measures increase to ω* (or use harmonic uniqueness and monotone exhaustion). This gives the upper logarithmic exponent. A finite-sampling upper exponent is also attainable with O(log(1/η)) Chebyshev points in the accessible x band: bounded differences at these nodes and the uniform geometric Chebyshev tail bound in the preceding note give a uniform difference O(η log(1/η)) on the interval. Feeding that bound into the same upper proof changes no exponent. This does not assert optimal sampling count.

### Lower: bounded positive-density perturbations from inner functions

Given a real-coefficient finite Blaschke product B̃(w) with B̃(0)=0, put u=2v²−1=cosϑ and define

    ψ(v)=4v Im[ exp(iϑ) B̃(exp(iϑ)) ].

Then |ψ|≤4 and, exactly,

    ∫₀¹ ψ(v)/(1−xv²) dv = (π/2)(1+w)² B̃(w).

Indeed use the generating function of the Chebyshev polynomials U_n of the second kind and their orthogonality with weight sqrt(1−u²), and note that sqrt(1−u²) U_n(u)=sin((n+1)ϑ), du=4v dv. Thus θ_±=f±εψ remain admissible for fixed small ε and share ∫θ=f. This realizes the analytic perturbations within the bounded positive spectral densities rather than merely in an unconstrained function class.

Choose the positive Green equilibrium measure μ of K in the unit disk, with potential U(w)=∫−log|(w−a)/(1−a w)| dμ(a) and equilibrium constant V>0. The interval slit is regular, so U=V on K and U=0 on the circle, giving U(w*)/V=ω*. Approximate μ weakly by equal-weight N-point measures with nodes a_j∈K and use

    B̃_N(w)=w ∏_(j=1)^N (w−a_j)/(1−a_j w).

At w*, the normalized log magnitude tends to −U(w*). On K its sup magnitude is at most exp[−N(V−o(1))]. For the latter, truncate the continuous Green kernel at height M; the truncated equilibrium potentials increase uniformly to V on K by compactness and Dini's theorem, and the truncated finite-node potentials converge uniformly there by weak convergence and uniform continuity. Removing truncation can only increase the potential. These are the standard condenser/Blaschke ingredients; see [Fisher and Saff](https://www.math.vanderbilt.edu/saffeb/texts/169.pdf) and compare [Grabovsky and Hovsepyan](https://arxiv.org/abs/1907.13325) for other analytic-continuation classes and norms. The transform embedding above is the part specific to this composite model.

Choose N proportional to log(1/η)/V with arbitrarily small slack to make the entire band difference at most 2η. The target difference is then η^{ω*+o(1)} in the logarithmic sense. Admissible θ can be approximated by binary phases matching their cell masses as in the preceding note, uniformly for x∈[0,x*] and with arbitrary slack at each N; the resulting rational reciprocal responses have coated-disk/laminate realizations. Thus the indistinguishable pair exists in the physical homogenization closure, not merely in the analytic function bounding class.

Replay: python3 check.py | cmp - replay.txt. The checker verifies the first three exact Chebyshev kernel moments underlying the perturbation transform, not a numerical value of harmonic measure.
