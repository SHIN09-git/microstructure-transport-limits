# Sharp Hölder-regular population resolution at the touching diffusion threshold

Research note, author checked, not peer reviewed. In the [factor-four mixed-boundary model](../mixed-boundary-ddt-factor-four/README.md), the total blocking conductance weight is [only logarithmically estimable](../mixed-boundary-ddt-touching-density-cap/README.md) at b=4a with bounded densities. Here the two physical density functions are each uniformly β-Hölder **on their admitted interval [a,b]**, 0<β≤1. Their zero extensions need not be continuous, and the effective signed density may jump at the touching time b. In this stronger class the sharp worst-case error for that one weight is
```
(log(1/δ))^(−(β+1))
```
for sup noise δ on a fixed low-frequency band as before. The upper uses piecewise trace cancellation rather than pretending the effective signed density is itself Hölder across the touching point. The lower keeps transmissive total weight fixed and holds on a class with an interior positive background and room within the smoothness and density caps. No conclusion is claimed about co-varying boundaries in a real electrode.

## 1. Cancel the two trace contributions before applying smoothness

Let h be the signed density discrepancy of two feasible effective measures in the angular representation: map τ∈[a,4b] affinely to z∈[−1,1], set z=cos θ, and include the Jacobian (and factor 1/2 for the double cover) in h on the full angular circle. The total blocking difference is ∫1_S h, where S is the even arc corresponding to τ>b. The function h is even and is C^β up to the endpoints from each side of S; it can have distinct side traces at the jump, but each side's traces at the two symmetric endpoints agree. This follows from the dilation formula and the piecewise smooth change of coordinate. The C^β constants are uniform.

Let P_m denote the convolution of 1_S with the even Jackson kernel J_m of the bounded-density note. It has degree 2(m−1), bounded sup norm, and preserves the global integral. Define the positive leakage `A_m=∫_(S^c) P_m`. For large m, `c/m≤A_m≤C/m`. The upper follows from the translated arc leakage O(|t|) and the first angular moment of J_m. For the lower take t∈[1/(2m),1/m]: the translated arc leaks exactly length |t| for sufficiently small t; the kernel is ≥c m there because its numerator is bounded below, its denominator O(1/m), and its unnormalized total mass ≲m³. Integrate on that t window.

Choose a fixed integer K_0 large enough that `A_(K_0 m)≤A_m/2`. The polynomial
```
Q_m = [A_m P_(K_0 m) − A_(K_0 m) P_m] / [A_m−A_(K_0 m)]
```
has bounded linear-combination weights and makes ∫_(S^c) (Q_m−1_S)=0 exactly. By preserved total mass its error integral on S is also zero. Hence one may subtract the constant angular trace of h on each region in evaluating ∫(Q_m−1_S)h. The residual value difference there is O(dist(θ,∂S)^β), using the common value at the two side-specific symmetric endpoints.

For each m,
```
∫ |P_m−1_S| dist(θ,∂S)^β dθ ≤ C ∫ J_m(t)|t|^(β+1) dt
  ≤ C m^(−(β+1)).
```
The first inequality follows by expressing the difference as convolution of translate discrepancies: their support lies within distance |t| of the boundary and has length O(|t|). For the second, the usual bound `J_m(t)≤C m^(-3) min(m^4, |t|^(−4))` yields that moment for β+1≤2. It applies to Q_m by its bounded weights. This proves a functional approximation **even in the presence of the jump**. Q_m is even and has degree O(m), uniformly bounded sup norm, so its real-time polynomial coefficient norm at weight K from the noisy moment estimate is ≤C_1^m as before. Consequently the data plus approximation error is `C[δ^α C_1^m+m^(−(β+1))]`. Taking m a small fixed multiple of log(1/δ) gives the stated upper.

## 2. Matching Hölder lower

As in the bounded-density lower, work on a fixed symmetric small time interval around b and let x be its coordinate in [−1,1] with zero at b. For even n set M=n+4 and define
```
f_n(x) = n^(−β) (1−x²) sin(M arccos x),  |x|≤1,
```
with zero extension outside. These are uniformly β-Hölder: the unscaled function has sup norm ≤1, vanishes at the gluing endpoints, and has Lipschitz norm O(M) (the factor 1−x² cancels the derivative's potential reciprocal square root). Interpolating the two pointwise difference bounds gives the result. Since M is even the perturbation also vanishes at x=0; either restriction at the touching point, extended on its own physical interval, retains the same Hölder bound.

Multiplying a polynomial of degree at most n by 1−x² gives a polynomial of degree at most n+2, and the substitution x=cos θ makes its product with sin θ sin(Mθ) orthogonal by cosine orthogonality at modes n+3 and n+5. Thus all moments through n vanish. The upper-half integral is
```
n^(−β) ∫_0^(π/2) sin³θ sin(Mθ)dθ
  = −n^(−β) cos(Mπ/2) · [3M/(4(M²−1)) + M/(4(M²−9))].
```
This identity follows directly by writing sin³θ=(3sin θ−sin 3θ)/4 and integrating the two products; cos(Mπ/2) is ±1. The magnitude is therefore ≍n^(−(β+1)). Embed this signed perturbation in positive physical densities as in the preceding note: the high half maps back to the difference in blocking density, and the transmissive difference is the low half plus that mapped-back density. Restrictions and quarter-dilation have fixed finite Hölder cost and a sufficiently small fixed amplitude meets both physical caps around the positive reference. The zeroth moment preserves total transmissive weight.

The kernel T(iωτ) has geometric polynomial approximation on the chosen small time interval uniformly on each fixed compact ω band, by the same right-half-plane Taylor argument from the bounded-density note. Cancellation of the first n moments thus makes the two data curves exponentially close, even though the blocking weights differ by order n^(−(β+1)). Choose even n of order log(1/δ), with the constant large enough that the same midpoint observations fit both models. This proves the matching lower rate under the stated priors.

## Replay

Run `python3 check.py | cmp - replay.txt`. It checks the exact shifted cosine degrees, two-scale trace-cancellation algebra, and an exact trigonometric coefficient version of the half-interval moment. The model assumption is Hölder regularity of the two *physical* densities separately, not of the whole inferred signed curve.
