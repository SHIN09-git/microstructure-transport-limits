# Sharp extrapolation rate for phase activation outside the measured contrast band

Author-checked continuation of the [inside-band noise result](https://github.com/SHIN09-git/microstructure-transport-limits/blob/cf9d3d147dba4c1ac6381a1fe527a43d75bbc32d/arrhenius-noisy-band-minimax/README.md), not independently reviewed or measured. Same fixed two-phase scalar microstructure, directional response and exact intrinsic contrasts, deterministic normalized conductivity error ≤δ throughout the observation band. The objective is the local phase-power share, not a fitted crossover statistic. General continuation bounds and annular examples are classical; see [Trefethen (2020)](https://doi.org/10.1007/s10543-020-00802-7) and [Grabovsky–Hovsepyan](https://arxiv.org/abs/1812.07068). Here the lower comparison functions are proved realizable by actual two-phase conductors at the **same prescribed fraction**.

Let the measured contrast band be [A,B]⊂(0,∞), A<B, and let x₀>0 be strictly outside it, x₀≠1. Map x to z=(sqrt(x)−1)/(sqrt(x)+1), so the band is a closed slit I⊂(−1,1) in the unit disk and z₀ lies off the slit. Let ω(z₀) be the harmonic measure of the slit, with Dirichlet value one on both sides of I and zero on the outer circle. Then the minimax absolute error for w(x₀) is

    Θ( δ^(ω(z₀)) log(1/δ) ).

The upper bound holds geometry-independently. For the lower bound one may fix any volume fraction 0<f<1, even known to the estimator, and require both phases to wind parallel to the load. The exponent is between zero and one; it depends on the geometry of the measurement window in complex contrast coordinates, not on a material microstructural fit. Access to the entire noisy band is allowed in this theorem; no finite sample-count bound is claimed. If x₀=1 and f is supplied the target is instead known exactly.

## Upper bound

Use the bounded transform g(z)=(sqrt(k(x))−1)/(sqrt(k(x))+1) from the inside-band proof. It maps the unit disk to itself and satisfies |g(z)|≤|z|; its derivative and the inverse transformations are uniformly bounded in a fixed neighborhood of z₀. Two consistent conductors have conductivity values within 2δ on the band, so their g values differ by Cδ there. On the unit disk their difference is bounded by 2. The two-constants theorem applied to log of the modulus of that difference on the slit disk gives |g₁(z)−g₂(z)|≤C δ^ω(z), including near z₀. One can use interior outer circles and pass to the limit, or use boundedness at the outer boundary directly.

The harmonic ω is Lipschitz on a fixed neighborhood of z₀. Cauchy's formula on radius h=1/log(1/δ) therefore bounds the derivative difference at z₀ by C δ^ω(z₀) log(1/δ). Transform back to the conductivity and its derivative; k(x₀)≥min(1,x₀) ensures the ratio w obeys the same bound. An estimator selecting any admissible consistent response (or the midpoint of the possible target range) achieves it. This is a stability statement, not a practical prescription to perform noisy continuation beyond the band.

## Analytic lower comparison

The slit disk is conformally equivalent to an annulus r<|Φ|<1 for some 0<r<1; choose the slit as the inner boundary. By conjugation symmetry and a rotation choose Φ(conj z)=conj Φ(z). The holomorphic self maps of the annulus preserving its two boundary components are rotations, so the normalization is possible. On the two open sides of the slit the boundary limits are conjugate and of modulus r. At the real z₀ outside the slit, Φ(z₀) is real nonzero and Φ'(z₀) is nonzero, and

    ω(z₀)=log |Φ(z₀)| / log r.

For positive integers m consider S_m(z)=Φ(z)^m + (r²/Φ(z))^m. It agrees across the slit: on either side it is 2r^m cos(mθ), with opposite θ across the slit. Thus it glues holomorphically through the open slit, by reflection or Morera. It stays uniformly bounded by 2 since r<|Φ|<1, so the endpoints are removable. It is real on the real diameter and bounded by 2r^m on I. On a real point off the slit the leading term in its derivative is m Φ'(z₀) Φ(z₀)^(m−1); the relative reflected term is (r/|Φ(z₀)|)^(2m) and tends to zero. In particular P_m(z)=z² S_m(z) is uniformly bounded in the disk, has P_m(0)=P_m'(0)=0, is O(r^m) on the measured band, and |P_m'(z₀)|≥c m |Φ(z₀)|^m. The prefactor z² is why the excluded target z₀=0 has a different conclusion.

## Same-volume positive realization of the lower comparisons

For a real-symmetric analytic P bounded by a fixed M on the disk, Schwarz–Pick (or the disk derivative bound) gives |P'|≤M/(1−|z|²). Vertical integration to Re z then implies |Im P(z)|≤ M |Im z|/(1−|z|²). If sqrt(x)=s e^(iφ), 0<φ<π/2, the ratio on the right is tanφ/2. The trivial |Im P|≤M caps this near π/2; together they give |Im P(z)|≤C M φ uniformly. Thus for fixed c small enough depending only on f and M, the functions

    k_±(x)= x^f exp(±c P_m(z))

remain positive real at positive x, and their arguments remain strictly between 0 and arg x in the upper half-plane. They normalize at x=1 and have the exact normalized slope f. Their positive upper-rim imaginary parts give a positive harmonic-laminate representation by the [same slit-contour formula](https://github.com/SHIN09-git/microstructure-transport-limits/blob/f68bc00cd81a8338010948a4bd0ea2e1d61e2665/arrhenius-logarithmic-switch-sharpness/README.md). The size of k_± is bounded by C|x|^f; the keyhole circular errors vanish as before. Here the annulus map also extends across the outer circle locally by Schwarz reflection, so the rim limits are defined away from the ends of the physical cut.

Hence positive atomic approximation and then finite parallel/serial stripes realize both responses uniformly over the real band and in target derivative to arbitrary precision, with the exact fraction f after small pure-phase adjustments. On the measured band the two analytic conductivities differ by O(r^m), while the difference in their shares at x₀ is exactly 2c x₀ (dz/dx)|P_m'(z₀)|. Choose m=ceil(log(C/δ)/|log r|) with C large enough; then the response difference is less than δ on the band and the share separation is ≥c δ^ω(z₀) log(1/δ). Take finite realizations close enough to preserve these strict bounds. The midpoint observation of the two actual band curves is compatible with either, proving the lower bound.

## An elementary exponent enclosure for a centered band

For a centered slit [−a,a], 0<a<1, let u(z)=log |(z+sqrt(z²−a²))/a| with the branch exterior to the slit. This is harmonic off the slit and zero on it. On the outer circle, arcosh(1/a)≤u≤arsinh(1/a), because its level ellipses have semiaxes a cosh(u), a sinh(u). Thus

    1 − u(z₀)/arcosh(1/a) ≤ ω(z₀) ≤ 1 − u(z₀)/arsinh(1/a),

from maximum-principle comparison with 1−ω. The checker prints an illustrative enclosure and verifies leading annular power identities; it is not an elliptic solver or experimental uncertainty model. Run python3 check.py and compare replay.txt.
