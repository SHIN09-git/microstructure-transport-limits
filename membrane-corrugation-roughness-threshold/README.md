# A sharp H^(3/2) corrugation threshold for the scaled membrane crossover

Research note, author checked, not peer reviewed. The [sinusoidal membrane calculation](../sinusoidal-membrane-exact-crossover/README.md) can be extended to an arbitrary Lipschitz periodic corrugation, and the exact formula reveals a regularity threshold. We keep its identical homogeneous bulk density |e|², extruded twin graph interfaces z=ε F(x) and z=1/2+ε F(x), imposed E=e_x⊗e_x, and **membrane-only** surface energy. Displacements are regular weak traces (completion of smooth periodic trial fields using bulk H¹ and tangential membrane energy, for fixed geometry); no edge spring, bending stiffness, residual tension, nonlinear load, or manufacturing interpretation is included.

Write F(x)=mean(F)+Σ_(j≥1)[a_j cos(k_j x)+b_j sin(k_j x)], k_j=2πj. Define
```
D(k)=4k sinh²(k/4)/[3 sinh(k/4)cosh(k/4)+k/4],
C_F= Σ_(j≥1) k_j^4(a_j²+b_j²)/(4D(k_j)).
```
If nonconstant Lipschitz F lies in H^(3/2), C_F is finite and positive. If ε↓0 and λ ε²→β∈(0,∞), the limit is
```
ε² W_(ε,λ)(E) → 2β/(1+2β C_F).
```
If λ ε²→∞ it tends to 1/C_F. If Lipschitz F is **not** in H^(3/2), then ε² W_(ε,λ)(E)→0 for **every** λ=λ(ε)>0, including λ ε²→∞. This does not imply the unscaled stiffness is bounded, and does not identify its finer rate in the rough case. The threshold controls this particular membrane scaling and is not a surface bending regularity statement.

## 1. Bounded compliance case

The trace-space limit from the sinusoidal note is the minimization of
```
∫ |e(U)|² + β Σ_j [1−L_j(U)]²,
L_j(U)=<F'', Z(·,z_j)>,  z_j=0,1/2,
```
where U=(X,0,Z) is y-independent after convex averaging and the horizontal X traces are constant on each flat interface. For β=∞ impose L_j=1. For a Lipschitz F in H^(3/2) the same lower derivation is rigorous: the shifted graph traces of bounded H¹ fields are uniformly H^(1/2) via the uniformly Lipschitz shear z↦z−ε F(x), compact into L², and their weak H^(1/2) limits are the flat traces (vertical integration identifies the L² limits). Thus the F'' pairings converge weakly, because F''∈H^(-1/2). The axial identity making X traces constant is tested against smooth scalar functions: its `F' ∂_x Z_j` term is legitimate under this test by pairing ∂_x Z_j∈H^(-1/2) with the smooth test times F'∈H^(1/2). Initially on smooth trial fields, the identity and its test form extend under the stated closure to all admissible traces. Multiplication by ε then gives the same vanishing horizontal distributional derivatives. The Jensen penalty and bulk weak lower bound follow as before.

For recovery, take smooth U satisfying the flat constraints, shift it by the same graph shear, and add the small horizontal correction that makes each axial numerator exactly 1−L_j(U). Its derivative along x is in L² since F'∈L∞ and U is smooth, so the recovery traces belong to H¹ on the graphs. It is an admissible weak trial for the closure: approximate F uniformly and in W^(1,2) by smooth periodic mollification (with uniformly bounded slopes), and approximate the one-dimensional horizontal corrections in H¹. Composing the smooth base fields with the smooth shears in the bulk then gives convergence in H¹; restricting these to the **actual fixed graph** gives convergence in tangential H¹ by the chain rule and convergence of the slopes in L². Thus the claimed limiting trial is obtained without assuming a smooth corrugation. Smooth density under the flat horizontal constraints is as in the prior note, and L_j is continuous, so the β=∞ constraints may be restored by small smooth vertical corrections.

Half-period averaging in z again makes L_0=L_1=l. Each real horizontal Fourier block is independent in the bulk energy. For vertical trace coefficient v in one cosine or sine block at wave number k, with the horizontal component zero at the sheets in that block, the least bulk cost is D(k) v² by exactly the same strip Euler calculation at that k. The linear functional l on the vertical coefficients has components `−k_j² a_j/2` and `−k_j² b_j/2`. Cauchy–Schwarz in the diagonal bulk cost, attained by the corresponding representer sequence when C_F is finite, gives minimum bulk energy l²/C_F. Minimizing `l²/C_F+2β(1−l)²` proves the finite β formula; l=1 gives β=∞. In the stated range k≥2π,
```
D(k)/k = 4 tanh(k/4) / [3+(k/4)/(sinh(k/4) cosh(k/4))]
```
is uniformly above zero and below infinity. Hence C_F is comparable to Σ k_j³(a_j²+b_j²), giving precisely the H^(3/2) threshold.

## 2. Unbounded compliance and exact release at scaled cost tending to zero

If F is Lipschitz but C_F=∞, take the finite-mode upper construction with l=1 supported on the first N Fourier modes of smooth U (the actual corrugation still remains F, not its truncation). Pairings with smooth flat traces are then well-defined by `<F'',Z>=−∫F' Z'`; only the used modes affect them. The least bulk cost for that finite field is 1/C_(F,N), where C_(F,N) is the partial sum. Smooth approximation of the strip minimizers and a small smooth vertical correction keep l=1 exactly. Now use the same shear and H¹ horizontal correction; it makes the membrane strain identically zero on both sheets for each ε. This remains admissible by the just-described trace approximation, which did not require H^(3/2) regularity for these smooth test fields. For each fixed N and small ε its scaled bulk cost approaches 1/C_(F,N), up to arbitrarily small smooth-approximation loss. This is an upper bound for **any** λ(ε), without a diagonal claim about simultaneous Fourier truncation and ε. Let N→∞ after taking the limsup in ε; the costs tend to zero and nonnegativity proves the result.

A triangle-wave Lipschitz corrugation already has C_F=∞ (its nonzero harmonics decay quadratically, giving a harmonic divergence after the k³ weight). Corners are not necessary for the mathematical threshold: take (F'(x)=sum_{m≥1}2^{-m/2}cos(2π 2^m x)), with zero mean, and integrate periodically. Splitting the slope's dyadic series at wavelength h shows its difference over distance h is O(h^(1/2)); F is C^(1,1/2). Yet the integrated Fourier coefficients yield a nonvanishing contribution of constant order at each occupied mode to Σ k³|Fhat|², hence divergence. In both cases the result is only an asymptotic for the membrane-only energy, not an assertion that unresolved roughness is physically harmless.

## Replay

Run `python3 check.py | cmp - replay.txt`. It checks the finite diagonal-compliance minimizer with rational mode data and the exact lacunary divergence scale. The rough-trace extension and threshold are established by the preceding analytic comparison.
