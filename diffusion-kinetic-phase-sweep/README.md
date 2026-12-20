# One harmonic frequency with a calibrated local-kinetic sweep can identify pure and mixed diffusion geometries

Author-checked research note, not independently reviewed or experimentally validated. This provides a positive counterpart to [the full-spectrum spherical/planar alias](https://github.com/SHIN09-git/microstructure-transport-limits/blob/a49dda19b756c08a27653b9cfba72c0316a1c16a/diffusion-sphere-planar-alias/README.md). It is different from guessing a kernel from a Nyquist shape. The extra input is an independently calibrated common **specific interfacial resistance on each individual parallel surface branch**, varied over an open interval while geometry, diffusivity and bulk capacity remain unchanged. A lumped series resistance after the branches are summed does not do this. Neither [the Song–Bazant DDT framework](https://doi.org/10.1103/PhysRevLett.120.116001) nor the motivating [integrated galvanostatic/impedance active-area study](https://doi.org/10.1016/j.electacta.2025.147949) is asserted to have performed this idealized sweep.

## Model and theorem

There are arbitrary positive finite exposed-area measures among reflecting slabs, radial long cylinders and spheres (dimension d=1,2,3), with known common D>0. The radius or slab diffusion length is ℓ; write α=ℓ/d=particle volume per active area. All α lie in a known interval [u,v] with 0<u<v<∞. A finite collection of geometries with the corresponding distinct first correction constants works more generally, as stated below. Let y_d(iω,α) be the normalized per-area diffusion admittance with a common imposed electrochemical potential/concentration convention. At a selected sufficiently small **single** positive harmonic frequency ω, take the exact phase curve as one real parameter ρ is varied over any nonempty open positive interval:

    Y(ρ) = Σ_d ∫ y_d(iω,α)/(1+ρ y_d(iω,α)) dA_d(α).

Then the phase curve determines the separate area-weighted size distributions A_d up to one common positive multiplier. If the total active area is known, this fixes every A_d absolutely. Complex data with any known absolute gain also fix them. An unknown constant phase offset can be removed in this exact identification statement. With only finitely many ρ readings, even complex, arbitrary area distributions are not uniquely determined. With one positive-real Laplace s instead of a nonzero harmonic frequency, even a continuous ρ sweep with complex gain cannot in general label the geometries.

## 1. One harmonic frequency draws disjoint local-response arcs

The unit-Dirichlet solution in one particle is v_s=(I+sT_d)^−1 1 in the usual volume notation, where T_d is the inverse of −DΔ with zero exposed Dirichlet trace and center regularity or inactive reflection. Then y_d=s ∫v_s divided by active area. The zero-order volume and the exact torsion function τ=(ℓ²−z²)/(2dD) in the radial coordinate give

    y_d(s,α)/s = α − (s/D) a_d α³ + O(s²),
    a_d = d/(d+2).

The omitted coefficients are real; the series and its α derivatives converge uniformly for small |s| (radii in a fixed compact interval). For example the sup-norm of the positive inverse T_d is the maximum of τ, at most B=max_d d v²/(2D), and the dependence on α comes from powers α^(2n+1). Thus at s=iω, writing w=y/(iω),

    Re w_d(α)=α+O(ω²),  ∂_α Re w_d=1+O(ω²),
    Im w_d(α)=−ω a_d α³/D+O(ω³).

For each d the map is an embedded compact graph over its real part. At a common real abscissa x in two such graphs, α=x+O(ω²) for both and x≥u/2. The imaginary ordinates differ by (a_j−a_d) ω x³/D+O(ω³). The first term wins uniformly for sufficiently small positive ω since the a_d are distinct. Thus the phase-sensitive complex local admittances occupy disjoint arcs. Their physical quadrant is strict: the energy identity for unit Dirichlet trace gives Re y_d=D ∫|∇v|² per area >0 and Im y_d=ω ∫|v|² per area >0. Exchanging sphere and slab changes the low-frequency pattern only slightly (the imaginary gap in w is order ω and hence the transverse gap in y is order ω²), so this absolute uniqueness does not give a practical noise bound.

## 2. The kinetic-parameter curve is an ordinary Cauchy transform of those arcs

Set z_d(α)=−1/y_d(iω,α). These images of the separate compact arcs under the same injective Möbius map are disjoint embedded arcs in the **upper** half-plane. Let µ be the pushforward of all exposed area to their union Γ. Then

    Y(ρ) = ∫_Γ (ρ−z)^−1 dµ(z).

Suppose first that complex Y is known. If two datasets agree on a real interval, the difference Cauchy transform vanishes in its full domain off Γ by analytic continuation: the plane complement of finitely many pairwise disjoint embedded arcs is connected. In this case the arcs are smooth simple images of compact graphs, with positive pairwise separation; paths can be detoured near each graph arc around an endpoint. These arcs have planar measure zero. The difference Cauchy transform is locally integrable on the whole plane by Fubini and local planar integrability of 1/|ρ−z|, so it vanishes almost everywhere. The distributional identity ∂_barρ[(ρ−z)^−1]=π δ_z now says the measures are equal. This is also the polynomial approximation uniqueness on compact zero-area arcs with connected complement; no two-dimensional area-supported inverse is asserted. Distinct arcs label d, and invertibility of each arc parametrization recovers its size distribution.

For phase alone, on the closed lower half-plane Y(ρ) never vanishes: each term 1/(ρ−z) has strictly positive imaginary part as Im z>0, so their positive mixture does also. For two candidate measures the quotient Q=Y_1/Y_2 is analytic in the lower half-plane and in a neighborhood of every point of the real axis (the compact arcs stay a positive distance above it). Equal phases on an interval imply Q is real-positive there, and real on the entire real axis by real-analytic continuation. Schwarz reflection across the real axis glues it to an entire function. For |ρ| large in the closed lower half-plane, Y(ρ)=A_tot/ρ+O(|ρ|^-2) because the support is bounded. Thus Q is bounded there and, by reflection, everywhere. Liouville gives one positive constant, and the complex-data uniqueness then gives equality of the normalized area measures. If one phase curve has an unknown constant offset, equality modulo 2π on the interval makes the difference of the continuous true phases constant everywhere on ρ>0; the true phases tend to zero as ρ→+∞, so the offset does not affect exact identification.

## 3. Why this is about a new measurement, not a rewording of a fixed frequency scan

At a real positive temporal s, the local admittances are positive real and, at small s, strictly increasing with α with nearly the same ranges containing a common nontrivial interval. On that overlap one can choose any positive common pushed-forward measure and pull it back to a pure sphere or pure slab ensemble. Then every ρ value gives the same Y even with absolute gain. The small nonzero **imaginary temporal** frequency gives complex separated arcs, not merely one more real moment.

Known D is substantial. For an unknown common D ranging over a sufficiently large interval, even a monodisperse geometry can be ambiguous at one harmonic frequency. Indeed for distinct d,d' start at ω=0 with candidate α'=α and D'=(a_(d')/a_d)D, and compare (Re w, Im w/ω). At ω=0 these values agree, and the Jacobian in candidate (α',D') is invertible because ∂_(D')[-a_(d')α'^3/D']≠0. The implicit function theorem continues the equality for small positive ω, giving equal local complex y and hence equal entire kinetic sweeps for equal areas. This observation does not exclude broader identifiability under additional size or diffusivity calibration.

A finite list of ρ readings gives finitely many real linear constraints on the area measures. On the interior of even one allowed geometry interval choose more disjoint smooth controls than constraints, including area and volume among the fixed linear constraints if desired. A real linear null direction exists; add/subtract a sufficiently small multiple to a positive smooth area density, obtaining distinct positive distributions with exactly the same complex samples. For continuum data the theorem is exact analytic continuation; it does not say how many noisy samples are sufficient or that varying electrode bias/temperature in a real material changes only ρ. An externally tunable temperature or bias may change D, the equilibrium-voltage derivative, the very contact area, or the distribution of microscopic local kinetic rates. Those changes lie outside this identification theorem.

## 4. A finite observation guarantee when the number of active classes is known to be bounded

The preceding finite-data obstruction is nonparametric. If independent information gives at most N distinct active geometry–length classes, two candidates are sums of at most N simple poles and Y=P/Q, with real positive total area as the leading coefficient of P, deg P≤N−1, and monic Q of degree at most N. Every pole is in the upper half-plane and there is no zero of Y on or below the real axis. Then *any* 4N−2 distinct positive ρ values with exact calibrated phases suffice for uniqueness up to area scale. To see this, phase agreement means

    P_1 conj(P_2) conj(Q_1) Q_2 − conj(P_1) P_2 Q_1 conj(Q_2)=0

at those real values, where conj acts on polynomial coefficients. The degree is at most 4N−2, but the top degree in this upper bound cancels (all leading coefficients are real); degree at most 4N−3 and the given roots force an identity. The continuous-phase argument then applies. If exact complex readings are used, 2N distinct values suffice by taking the numerator of the difference, whose degree is at most 2N−1. These counts are sufficient, not claims of minimax sample counts or stability. They assume phase calibration at the single harmonic frequency rather than an unknown arbitrary per-reading phase offset.

## 5. Optional positive-real variant with multiple temporal settings

An alternative uses positive-real Laplace s and the same kinetic sweep. For fixed positive s, inversion in ρ determines the pushed-forward real distribution of y/s, and all its moments. Across arbitrarily small s the power series jointly identifies any finite collection of radial dimensions with distinct a_d. In detail write y/s=α(1−a_d α²s/D+c_(d,2)α⁴ s²+...), with scaling giving that functional form. For a sufficiently large integer m and for j from zero through number-of-dimensions-minus-one, use the coefficient of s^j in the (m−2j)-th moment. It is a linear combination of the unknown geometry-specific moments ∫α^m dA_d, with coefficient polynomial in m of degree j and leading coefficient (−a_d/D)^j/j!. The square matrix determinant is a polynomial with nonzero leading Vandermonde proportional to the product of differences of a_d, hence is invertible for all sufficiently large m. Those high moments determine each positive finite measure on [u,v] after dividing a fixed α^m weighting. This exact result uses a continuum of s values; the harmonic-arc theorem above uses just one s.

For **two** geometries there is a separate finite positive-real temporal variant: the two exact kinetic sweeps at s and 2s already suffice at sufficiently small s. Let w=y(s)/s, a strictly monotone coordinate on each geometry interval. In w-space, the normalized response at 2s is the increasing graph G_d(w)=w−(s/D)a_d w³+O(s²), ordered strictly between the two geometries on their common w range. If two mixtures have the same first marginal, their differences restricted to each geometry are +ν and −ν in w, with ν a finite signed measure supported in the overlap. The second marginal equality makes (G_1)_#ν=(G_2)_#ν. A nonzero ν has a greatest support point by compactness; strictly increasing injective maps take it to different greatest support points, a contradiction. This second temporal option is not stated for three geometries, and the common-width harmonic result does not need it.

The checker verifies the exact first two radial coefficients and performs a synthetic complex-arc sanity check. It neither fits real EIS data nor certifies instrument separability.

    sha256sum -c SHA256SUMS
    python3 check.py | cmp - replay.txt
