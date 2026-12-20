# Continuum layered conductors with identical third harmonics and a strict fifth split

Author self-check; ideal periodic heat flow, no actual material test, implementation or priority claim. The classical electrothermal 3ω principle is due to [Cahill](https://doi.org/10.1063/1.1141498). The earlier [thermal-ring witness](../electrothermal-third-fifth-homometry/README.md) used discrete resistors. This note propagates the *exact* all-third alias and a strict higher-harmonic discrimination to a continuous two-phase laminate.

Consider a one-dimensional series conductor of period 12 (unit layer tiles), uniform thermal operator A=h−κ ∂_x² with periodic conditions, h,κ,C>0, and resistance density r(x)=b+d χ(x) with b,b+d>0, d≠0. Electrical current is the same along the series direction. To the retained order the local temperature factor is exactly 1+α θ, α≠0 common; no quadratic sensor coefficient, spatially varying thermal tensor, boundary contact heating or current redistribution is included. Take χ to be the union of unit tiles centered at positions S={0,1,4,6} or T={0,1,3,7} modulo 12. The tile patterns differ even up to translation/reflection (circular gaps differ).

For complex small current input, normalized third and fifth voltage coefficients are

    V3(s)=α ∫ r (A+2Cs)^(-1)r,
    V5(s)=α² ∫ r [(A+2Cs)^(-1)r] [(A+4Cs)^(-1)r],

where the products are bilinear in complex amplitudes. The perturbation derivation is identical to the discrete Joule model with pointwise multiplication in place of diag(r). Both conductors have the same reference isothermal resistance and exactly the same V3(s) at all frequencies: the Fourier transform of each indicator is the common unit-tile transform times its discrete structure factor, and the discrete circular pair counts of S,T match exactly. It follows that complete linear and complete third responses are indistinguishable in this continuous model.

## Fifth harmonic strictly differs in the steady limit for every h,κ>0

At s=0 each inverse is G=A^(-1). Expand the cubic V5; terms with fewer than three indicator factors are determined by mass and autocorrelation and cancel. The normalized contrast is α²d³ times Δ = ∫χ_S (Gχ_S)²−∫χ_T(Gχ_T)². Set η=sqrt(h/κ)>0, z=exp(−η), and Cη=sinh(η/2)/[κ η²(1−z^12)]. The thermal contribution at a local coordinate u∈[−1/2,1/2] from an indicator tile at directed range j=1,...,11 is

    F_j(u)=Cη [z^j exp(ηu)+z^(12−j) exp(−ηu)].

This follows by integrating the standard exponential Green kernel of the periodic screened Laplacian across the tile. Let D(j,k) be the difference of ordered triple counts (target high tile, two high input tiles) with directed offsets j,k. Terms with j=0 or k=0 vanish by equal pair counts. Expanding products and integrating u yields

    Δ=Cη²[(sinh(η)/η) P_same(z)+P_cross(z)],

with P_same(z)=∑D(j,k)(z^(j+k)+z^(24−j−k)), P_cross(z)=∑D(j,k)(z^(12+j−k)+z^(12−j+k)). The exact finite polynomial factorizations are

    P_same  = −2 z^4 (1−z)^4 (1+z)^2 (z²+1)(z²−z+1)(z²+z+1)^3,
    P_cross = −2 z^3 (1−z)^4 (1+z)^2 (z²+1)(z²−z+1)(z²+z+1)^2 (z^4−z²+1).

Every factor other than the leading minus sign is positive for 0<z<1. Thus Δ<0 at every positive heat sink and conductivity, so the two exact fifth responses are different and remain so at sufficiently small nonzero driving frequencies by analyticity. This conclusion does not say that their fifth contrast is nonzero at *all* complex frequencies (the discrete witness has that stronger property).

At short thermal length (η→∞), substituting these factorizations gives Δ∼−exp(−2η)/(2 κ² η⁴). Thus the continuous fifth-harmonic shape sensitivity can be exponentially small even though all lower data are exactly matched and the theoretical relative order breaks. In the weak-sink limit (η↓0), the signed contrast tends to −1/κ²; each underlying thermal response can have a divergent mean as sink is removed, so this is a contrast asymptotic for positive h, not a well-defined DC unsunk experiment. Numerical signal limitations are not assessed.

Run `python3 check.py | cmp - replay.txt`. Finite polynomial degrees are ≤22, so the check at 23 distinct rational arguments exactly certifies both polynomial identities by interpolation. It also certifies the circular autocorrelation counts. No special-function or numerical solve is trusted for the sign.
