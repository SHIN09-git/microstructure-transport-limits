# A Cattaneo body-source port has a simpler two-frequency witness

Author-checked research note; not peer reviewed. This concerns collocated **volumetric** heating and temperature observation on a bounded specimen (or an abstract spectral body-source model), not the optical surface flux port. Its physical forcing acts in the energy balance, not in the flux equation.

For a homogeneous Cattaneo law, writing dimensionless frequency p=τs and spatial eigenvalue a≥0 (diffusivity times τ times the Laplacian eigenvalue), the volumetric port eigenmode has normalized transfer

    f_a(p) = 1/[p+a/(1+p)].

Use a nonnegative self-adjoint spatial operator with compatible Fourier/Cattaneo boundary conditions (e.g. insulated walls), and a fixed matched volume source/observer profile. Its transfer is f(p)=∫ f_a(p)dρ(a) with the positive spectral measure of that profile, up to a common positive factor and real constant offset. Then:

* Every nonconstant single eigenmode a>0 fails the two-frequency positive-relaxation Gram determinant at any two distinct positive complex frequencies iω₁,iω₂. This includes the real overdamped roots, not just wave-like poles.
* Every profile with A=∫dρ>0, B=∫a dρ>0 and ∫a² dρ<∞ fails that determinant for sufficiently high frequencies iRr₁,iRr₂ with distinct fixed r₁,r₂>0. No sign conclusion is made for arbitrarily rough boundary-supported sources.

### Single eigenmode

From H_a=1/f_a=p+a/(1+p), the kernel

    [H_a(p)−overline(H_a(q))]/[p−bar q]
      = 1 − a/[(1+p)(1+bar q)]

is a rank-one positive kernel minus a rank-one positive kernel. The Stieltjes Gram kernel K_ab=(f_a(p_a)−overline(f_a(p_b)))/(−(p_a−bar p_b)) is its congruence by the nonzero diagonal f_a(p_a). In size two its determinant is negative, since the vectors (1,1) and (1/(1+p₁),1/(1+p₂)) are independent and a>0. Positive observation gain and a common real offset cannot alter this sign. Zero-mode f₀=1/p has determinant zero.

### Mixed profiles

At p=iω with ω→∞,

    f(p) = A/p − B/p³ + o(ω^{-3}).

Indeed the exact correction to 1/p is −a/[p(p²+p+a)]. For the limit ω²∫a/(p²+p+a) compare with ω²∫a/p². If a≤ω²/2, the magnitude of the pointwise difference is bounded by 2a(ω+a)/ω². In the complement use |p²+p+a|≥ω and bound the difference there by a+a²/ω. Integrating gives an error tending to zero, using both moments. For the two-frequency K, factor diag(1/p_j) on the left and its adjoint on the right. The resulting 2×2 matrix to order R^{-2} is

    A 11* − B[ h² 1* + h h* + 1 (h²)* ] + o(R^{-2}),
    h_j=1/p_j,

where h² is entrywise. Its quadratic form on (1,−1) is −B|h₁−h₂|²+o(R^{-2}), strictly negative, while the form on (1,1) tends to 4A>0. The determinant of the original K is therefore negative for large R. A finite mixture gives a special case, and admissible smooth spatial profiles are in the required operator domain.

This complements the [surface-flux threshold](../cattaneo-collocated-stieltjes-threshold/README.md): different forcing/readout ports do not have the same analytic identifiability. It is not a protocol for extracting parameters from published thermoreflectance phase plots or an assertion about every non-Fourier law.

Replay: python3 check.py | cmp - replay.txt. The exact rational check exercises an eigenmode below and above the surface-port cutoff and a mixed-profile finite example.
