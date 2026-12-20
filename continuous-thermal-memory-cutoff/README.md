# Positive relaxation cutoff with a continuous thermal memory spectrum

Author-checked research note; not peer reviewed. Extends the [finite exponential spectrum](../positive-exponential-thermal-memory-cutoff/README.md) to arbitrary nonnegative spectra in the scalar homogeneous halfspace.

Let κ(s)=k∞+∫(s+r)^{-1}dμ(r), k∞≥0, where μ is a nonzero nonnegative measure on [0,∞) with ∫(1+r)^{-1}dμ<∞. Define r₀=inf supp μ and q*=sup_{0<x<r₀} Cx/κ(−x), with the empty supremum interpreted as 0. For C>0, Z_q=[κ(s)(Cs+qκ(s))]^{−1/2} is Stieltjes if and only if 0≤q≤q*. A material with nonzero memory support extending down to arbitrarily small rates therefore has positive relaxation only at the planar mode q=0, however weak that slow part may be. For μ=0 and k∞>0 all modes pass. This does not give finite noisy detectability or tissue/device/material calibration.

### Lower side

The q=0 response is Stieltjes because sκ(s) is complete Bernstein and the reciprocal square root preserves the Stieltjes sign. For q<q* positive pick a single x∈(0,r₀) with q<Cx/κ(−x). Approximate μ by finite positive measures with supports in [r₀,∞), so that κ_n converges at positive real frequencies and at −x. One construction truncates at n and replaces the finite measure (1+r)^{-1}dμ restricted to that interval by simple quadrature using cells of mesh tending to zero, weighting the resulting atom by 1+r; the kernels (1+r)/(s+r) are bounded and uniformly continuous on this domain for each such fixed s. The finite-pole theorem gives a Stieltjes response for all large n, since q<Cx/κ_n(−x) and their slowest rate is at least r₀. The Stieltjes cone is closed under finite pointwise limits on the positive real line by weak compactness after normalization with (1+r)^{-1} on [0,∞], counting the additive constant at infinity. Take the limit, then q↑q* when q*>0. The cutoff is finite for finite r₀ since κ(−x)≥κ(1)>0 in the gap.

### Upper side: nonnegative Taylor coefficients are incompatible

Fix q>q*. Put K(x)=κ(−x) and D(x)=qK(x)−Cx. For x<r₀ near r₀, D(x) is bounded away from zero: for r₀>0 and x>0 it is at least (q−q*)κ(1); for r₀=0 and x<0 sufficiently close to zero, it is at least q κ(1). The original response continues as the positive square root reciprocal along the real gap x<r₀, because K,D>0 there. If Z_q were Stieltjes, its relaxation measure would have no mass below r₀: continuation is analytic and real near every point of this interval, including zero when r₀>0, so Stieltjes inversion precludes support there. If r₀=0 the same support statement is automatic.

Choose x₀<r₀ sufficiently close to r₀, and expand in t=x−x₀ with ordinary Taylor coefficients. Both K and Z_q(−x) must have nonnegative coefficients, by the positive integral representations; their constant coefficients are positive. In particular T(x)=K(x) Z_q(−x)² has nonnegative coefficients and T_n≥ Z_q(−x₀)² K_n. Its radius is therefore at most r₀−x₀: for each ε>0 the nonzero μ mass on [r₀,r₀+ε] bounds K_n below by that mass divided by (r₀+ε−x₀)^{n+1}, and take nth roots and ε↓0.

On the other hand D(x)T(x)=1, D₀>0, D₁=qK₁−C≥−C, and D_n≥0 for n≥2. Matching coefficients forces

    D₀ T_n ≤ C T_{n−1}      (n≥1).

Hence T has radius at least D₀/C, independently bounded below near r₀. Choosing r₀−x₀<D₀/C gives a contradiction. This handles singular as well as continuous μ, extrema at a spectral endpoint as well as in the gap, and r₀=0 without requiring a positive atom.

For example, on rates [2,3] at constant spectral density 1 with no instantaneous term, the threshold maximizes x/log((3−x)/(2−x)) over (0,2) when C=1. In contrast any nonzero additional spectrum whose essential lower edge is 0 forces q*=0. The latter is an exact identifiability boundary, not a signal-size guarantee. The model's coefficient function and Stieltjes positivity are distinct; see the [all-mode discussion](../all-mode-thermal-positive-relaxation/README.md).

Replay: python3 check.py | cmp - replay.txt. The elementary rational check exercises the upper-side recurrence and its support-radius comparison in a finite model. The proof applies to measures without quadrature discretization.
