# Sharp quadratic sign excursion under near-proportional transport, with no electrical contrast bound

Research note, author checked, not peer reviewed. This supplies a matching construction for the [near-proportional sign protection](../proportional-transport-sign-obstruction/README.md). All coefficients are nondimensional; no Wiedemann–Franz claim about actual total thermal conductivity, laboratory device, or material ranking.

**Result.** Without a uniform upper bound on phase electrical contrast, the largest permitted departure from the same-sign constituent Seebeck range under σ≤k≤(1+h)σ has exact order τ h² (for fixed small supplied 0<τ≤τ_0 and h small). The upper bound is the previous theorem with c=1; this note proves an explicit lower bound using four scalar isotropic phase types and a reflection step for a longitudinal axis. The electrical contrast in the family grows like h^(−2), so this does **not** establish sharpness among uniformly bounded electrical contrasts. The local S may all be chosen strictly positive and ≤τ.

## Construction

Let M=h^(−2). First compute the thermal and electrical cell tensors separately at zero coupling. Form two rank-one laminates:
1. Equal halves of phases σ=1 and σ=M, with k=σ in each, normal n_1=(4,3)/5. The high phase here is the target.
2. Equal halves σ=M and σ=4M, normal n_2=(−3,4)/5. Set k=M(1+h) in its low-σ half, and k=4M in the other.

Let K_1 be the first thermal/electric tensor and K_(2,E), K_(2,T) the second electrical and thermal tensors. Use these precursor types in an outer laminate with normal y and type-1 fraction
```
w(h)=144/625 − (384/3125)h .
```
Then laminate the precursor and its y reflection in equal fractions normal to x, as in the earlier examples. This retains the x block and makes the x axis spatially decoupled for both channels, including finite coupling in the laminate limit.

For a scalar laminate with spatial normal n and equally weighted constituents a,b, its tensor is T I+(H−T) nn^T with T=(a+b)/2 and H=2ab/(a+b). Divide all scalar tensors by M for the following zero-coupling computation; the first laminate phase values become h² and 1, the other values become (1,4) in the electrical problem and (1+h,4) in the thermal problem. The formulas extend analytically to h=0 for the quantities used here, even though the normalized first-rank tensor becomes singular there. For the type-1 macroscopic thermal or electrical loading, before expanding down to its fine layers, the gradient with imposed mean e_x is (1,f), where
```
f_E,T = (1−w)( K_(2,E,T)[y,x]−K_1[y,x] ) /
        ( w K_(2,E,T)[y,y]+(1−w)K_1[y,y] ).
```
Here the formula uses the rescaled tensors on both sides equally. It follows from the common y flux and zero average y gradient. The denominator stays positive even at h=0.

The exact Taylor data are
```
f_E(0)=f_T(0)=3/4,
f'_E(0)=1125/3367,    f'_T(0)=−1125/3367,
Σ_0,xx/M at h=0 (limiting value) = 8/5.
```
For verification, holding w=w(0) first gives ∂_w f=−1171875/430976 for either profile and the partial h derivatives 0 (electric) and −2250/3367 (thermal), then insert w'(0). The pure electric x effective value follows by the scalar normal-y Schur formula in the original example note; it is unchanged by the final reflect-and-stack step. The exact rational replay below computes these expansion coefficients without finite differences.

Inside the fine target, the normal force component is the imposed type-1 component multiplied by H_1/M=2h²/(1+h²), so is O(h²). The tangential component along (−3,4)/5 is (4/5)(f−3/4), hence +d h+O(h²) for the electrical and −d h+O(h²) for the thermal problem, with d=900/3367. Both estimates hold in the reflected targets with the same alignment after reflection. The target volume m(h)=w(h)/2.

## Cross readout and uniform finite coupling

Let g_E and g_T denote the uncoupled electrical and thermal gradient solutions, respectively, both with affine mean e_x. Put λ=Σ_0,xx, and write T_h for the set of targets in both reflected motifs. Assign normalized s=1 on T_h and zero elsewhere. The weighted open-circuit pairing of the variable-electrical theorem, using the electrical baseline g_E/λ normalized to mean current e_x, gives the exact scalar normalized coefficient
```
S_eff,xx/τ = λ^(−1) ∫_(T_h) σ g_E·g_τ .
```
At zero coupling the right side, with g_T in place of g_τ, and the corresponding two weighted target energies are
```
λ^(−1) ∫_(T_h) σ g_E·g_T = −c_0 h² + O(h³),
λ^(−1) ∫_(T_h) σ |g_E|² = c_0 h² + O(h³),
λ^(−1) ∫_(T_h) σ |g_T|² = c_0 h² + O(h³),
c_0=(144/625)d² / (2·8/5)=58320/11336689>0.
```
Indeed in the target σ=M, and the inner normal products contribute only O(h⁴) before multiplying the common M/λ factor. The target support and precise σ/k alignment are prescribed; this is not a random-morphology result.

The weighted projection argument applies at each finite h without dependence on σ's contrast in the weighted norm: k≥σ gives ∥g_τ−g_T∥_σ≤τ²∥1_(T_h) g_T∥_σ. Thus the finite-coupling shift of the normalized ratio is at most `τ²(c_0 h²+O(h³))` by the two target energies and Cauchy–Schwarz. For example any fixed τ_0≤1/2 gives a negative margin of order h² for small h. To give strictly positive local coefficients bounded by a supplied τ, start with (τ/2)1_(T_h) and add a common scalar τ c_0 h²/16. This preserves a strictly negative effective value proportional to τ h².

As before, the full result is attained in the exact iterated laminate limit. There are finite periodic approximants with the same sign at each fixed h,τ by ordinary uniform positive definiteness for these fixed phases and continuity of the full coupled open-circuit readout. The constants in the displayed laminate inequalities are uniform in h on a small interval, but the microstructure scale ratios needed in periodic approximants are not estimated. This note does not require uniform ellipticity in the simultaneous h→0 limit; that would rule out the chosen electrical contrast scaling.

## Replay

Run `python3 check.py | cmp - replay.txt`. The rational replay computes the first-order coefficients with exact dual-number algebra and checks c_0, w(0), and the electrical limiting x coefficient. No simulated or measured transport is used as proof. For the distinction from near-homogeneous conductivities, compare the [exponential bound and construction](../finite-coupling-seebeck-exponential/README.md).
