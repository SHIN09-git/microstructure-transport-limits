# Power-matched laminate phases separate at cubic order at every non-cross-layer angle

Research note, author checked, not peer reviewed. This strengthens the [large-length, near-parallel cubic separation](../cubic-phase-planar-at2-pin/README.md) for the same [periodic straight planar AT2 pin](../angular-law-planar-at2-pin/README.md). For the two seeds b_1(x)=cos(2πx)+cos(4πx) and b_2(x)=cos(2πx)+sin(4πx), their powers and hence exact second-order response agree at all angles. The **third coefficient of b_1 is strictly larger** than that of b_2 at every fixed known λ>0 and every c∈(0,1]. At c=0 both pin energies are their common mean exactly. At c=1 the result refers to the averaged oblique limit, not a freely registered exactly parallel pin. These are damage-only model coefficients, not full phase recovery, elastic propagation, or a guaranteed finite-contrast sign uniformly as c or λ tends to zero.

The proof computes the relevant Fourier triad and gives a small, fully symbolic positivity algorithm. Its interval is all c∈(0,1], not an angle grid or a floating-point sweep. In particular at c=1 the coefficient separation has the simple formula, k=2πλ,
```
Δ(1,k)=3 k²(k²−k+2)(k²+k+2) / [8(k²+1)(k²+4)²].
```
This tends to 3/8 at long length and to 3k²/32 at short length.

## 1. The cubic coefficient from the first corrector

Rescale y by λ, so the mass coefficient of the homogeneous differential operator in normal y is 1, and the tangential wave numbers of the harmonics are ±k and ±2k. The energy has the homogeneous integrand `(v_y+c λv_x)^2+(1−c²)(λv_x)^2+v²` times 1/2 (x still period one). Let w be the first correction to v_0=exp(−|y|), solving the zero-trace variational problem with forcing −B_b(v_0,·), in the notation of the [weak-contrast derivation](../weak-contrast-planar-pin-angle-spectrum/README.md). Expanding its exact Hilbert-space resolvent gives the cubic coefficient +B_b(w,w)/2; no second-corrector field is needed.

Put p=c k and index a∈{−2,−1,1,2}. For y≥0 let
```
m_a=sqrt(1+(1−c²) k² a²),   s_a=m_a+i p a,   d_a=−1+i p a,
A_a=−i p/(a k²+2 i p).
```
The a-th Fourier component of w has normal factor `bhat(a) A_a (exp(−y)−exp(−s_a y))`. Indeed the half-line Dirichlet operator at that mode is −∂_y²−2 i p a ∂_y+1+a²k²; its forcing is −i p a bhat(a) exp(−y), and the denominator of the particular solution is a² k²+2 i p a. The growing exponential is forbidden and w vanishes at the pin. After reflecting the negative half, replace c by −c in these factors and cross derivatives; their bilinear integral factors are conjugated.

With B_ab=1−(k²−p²)ab, integrating all four exponential products on the positive half gives
```
T(a,b)=A_a A_b [
 (d_a d_b+B_ab)/2
 +(d_a m_b−B_ab)/(1+s_b)
 +(d_b m_a−B_ab)/(1+s_a)
 +(m_a m_b+B_ab)/(s_a+s_b)
].
```
The derivative pair comes from (∂_y+c λ∂_x) on each factor; the leftover gradient and mass pair give B_ab. Including the left half and the prefactor 1/2 leaves Re T(a,b). In the triad with nonzero cubic product the indices must be (1,1,−2) or its conjugate, with two ordered mixed pair contributions. Their product for b_1 is 1/8 real and for b_2 is purely imaginary, so the difference is
```
Δ(c,k) = Re[T(1,1)+2 T(1,−2)]/4.
```
More generally the cubic difference relative to the sine quadrature has the same coefficient multiplied by cosϕ for the shape cos(2πx)+cos(4πx+ϕ). This only describes this two-harmonic class.

## 2. Exact positivity certificate over the full parameter range

Let u=m_1, v=m_2 so v²=4u²−3. Set z=v+2u, h=z−3≥0, and Z=4z. Then
```
u=(z²+3)/Z, v=2(z²−3)/Z,
k²=p²+u²−1.
```
For all admitted c>0 and k>0, p>0 and h≥0. Define U=z²+3, V=2(z²−3), K=k² Z²=p²Z²+U²−Z² and W=2pZ². The A_a A_b factor above is
```
p² Z⁴ [−(ab K²−W²)+i(a+b)KW]
 / [(a² K²+W²)(b² K²+W²)].
```
The script directly substitutes these expressions into the four terms in T for each pair, clears real denominators by multiplying complex conjugates, and adds the seven distinct positive denominator groups using their product. Every denominator is a product of a positive integer, Z, and squared moduli of the nonzero quantities involved; no sign is lost. After taking out the shared positive p²Z⁴/4, the common numerator is a polynomial in p,h with 3,222 nonzero terms, each of strictly positive integral coefficient. Its restriction to h=0 is nonzero and positive for p>0. Hence Δ>0 throughout the physical domain. This computes the **polynomial**, not just values at sample angles. At h=0 we also cross-check the univariate polynomial identity against the displayed endpoint formula. The certificate uses polynomial expansion only, not numerical solving or unverified simplification.

## Replay

Use Python 3 with SymPy and run `python3 check.py | cmp - replay.txt`. The checker uses the integer polynomial ring and arithmetic only; its positivity assertion covers the continuum after the stated substitutions. The analytic cubic term follows from the homogeneous variational resolvent, and the sign of the higher-order remainder at finite ε is not certified here.
