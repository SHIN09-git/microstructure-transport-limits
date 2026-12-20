# One local conductivity reading improves extrapolated phase activation

Author-checked, not independently reviewed or measured. Uses the same noisy-band model and [harmonic-measure extrapolation theorem](https://github.com/SHIN09-git/microstructure-transport-limits/blob/3524796d1c239249641b564ab476434b18df571c/arrhenius-extrapolation-harmonic-measure/README.md). The design question is whether one extra reading *at the out-of-band target* helps infer its local activation share, even without a local temperature sweep or a directly measured slope.

Measured normalized conductivities on the contrast band [A,B] have deterministic error ≤δ. Let x₀ lie strictly outside [A,B] and differ from 1, with z₀ and slit harmonic measure ω as in the parent. In addition make one normalized conductivity reading at x₀ with error ≤C₀δ for fixed C₀. Then the minimax error in the phase-power share w(x₀) is

    Θ(δ^ω).

Without that reading the optimal rate has the additional factor log(1/δ). The improvement holds for an exact reading too, but the lower bound remains for actual two-phase geometries with the same prescribed f∈(0,1) and exactly the same local conductivity. This changes the asymptotic factor, not the harmonic-measure exponent. A local temperature sweep giving slope data is different and is not needed for this result.

## Upper bound: removing a known point value

For two consistent conductors use g(z)=(sqrt(k)−1)/(sqrt(k)+1), bounded by one on the disk as before. Their difference Δg has magnitude O(δ) on the slit and also at z₀. The analytic quotient

    H(z)=[Δg(z)−Δg(z₀)] / B_(z₀)(z),
    B_(z₀)(z)=(z−z₀)/(1−z₀ z),

is uniformly bounded on the full disk: the numerator vanishes at z₀ and the disk Schwarz lemma there gives |numerator|≤C|B_(z₀)|. The slit is at positive distance from that zero, so H=O(δ) on it. The same harmonic-measure bound gives H(z₀)=O(δ^ω), and consequently Δg'(z₀)=B_(z₀)'(z₀)H(z₀)=O(δ^ω). The value difference is already O(δ); the inverse transforms and division by local positive conductivity give the desired share bound.

## Lower bound at an exactly common local value

Use S_m=Φ^m+(r²/Φ)^m from the parent annulus. Replace its previous perturbation by

    P_m(z)=z²(z−z₀)S_m(z).

This is holomorphic, uniformly bounded and real on the real axis, with P_m(0)=P_m'(0)=P_m(z₀)=0. It is O(r^m) on the slit and |P_m'(z₀)|=|z₀² S_m(z₀)|≥c|Φ(z₀)|^m. The strongly positive sector argument of the parent applies to k_±(x)=x^f exp(±c P_m(z)) for fixed small c. It gives positive spectral densities, normalizations, and slopes k_±'(1)=f; also k_±(x₀)=x₀^f exactly. Their difference on the band is O(r^m), while the target shares differ by at least c |Φ(z₀)|^m. Choosing m based on δ as before gives the two claimed scales.

The exact common value is preserved through physical realization, not only in the analytic comparison. The datum (f,x₀^f) is in the interior of the attainable spectral pair: with fixed 0<f<1 and x₀≠1 the weighted geometric mean lies strictly between the harmonic and arithmetic means, and the two graphs of these value bounds are continuous locally in f. Per the [finite-reading exact anchoring proof](https://github.com/SHIN09-git/microstructure-transport-limits/blob/e48d899a15f46c4427893702408f1fe7c852ea70/arrhenius-finite-reading-certificates/README.md), add an arbitrarily small positive anchor measure with the exact same paired data to each spectral law and preserve (f,k(x₀)) under finite stripe realization by continuous weight adjustment. The approximation of the analytic k_± can be arranged uniform on the band: finite positive atomic laws can first preserve those data and approximate a fine real mesh of other contrast evaluations plus the target derivative via finite convex approximation, and uniform equicontinuity of the kernels on compact positive intervals completes the passage. The finite stripe estimates make the resulting geometry responses and derivatives arbitrarily close on the requisite sets. Thus there are two finite-geometry alternatives with identical target conductivity and band curves within 2δ, but power-share gap ≳δ^ω. The midpoint of their band curves and their exact common local value are indistinguishable observations.

This is a statement about one extra accurate reading at the precise target, not arbitrary additional noisy data elsewhere, and does not claim a measured battery has the adversarial phase geometry. Replay: python3 check.py verifies the annular factors and shows the change in scaling for a selected coordinate pair, without modeling a real instrument.
