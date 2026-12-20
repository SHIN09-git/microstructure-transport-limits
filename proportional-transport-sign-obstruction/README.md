# Nearly proportional thermal and electrical laws protect the Seebeck sign

Research note, author checked, not peer reviewed. This is a complementary no-large-reversal theorem to [the weak-contrast constructions](../variable-electrical-seebeck-reversal/README.md). It is motivated by (but does not assume) common proportionality of total thermal and electrical conductivity. Real total thermal conductivity includes lattice and other contributions, so the Wiedemann–Franz relation for the electronic component does not establish this hypothesis.

Let σ(x) be any bounded, uniformly positive definite symmetric electrical conductivity (it may be anisotropic and have large contrast). Let k(x) be open-circuit thermal conductivity and assume the pointwise Loewner prior
```
c(1−h) σ(x) ≤ k(x) ≤ c(1+h) σ(x),  c>0, 0≤h<1.
```
Use scalar local Seebeck S(x)∈[S_−,S_+] of width τ=S_+−S_−>0 and the local energy σ(E+Sg)·(E+Sg)+k g·g. Write Σ_0 for effective conductivity of σ alone. If τ²/c<1−h, define γ=1−(τ²/c)/(1−h)>0. Then, for every nonzero e, the open-circuit effective map satisfies
```
S_−−τ h²/[4γ(1−h)²] ≤ (Σ_0 e)·S_eff e / (e·Σ_0 e)
                     ≤ S_++τ h²/[4γ(1−h)²].
```
The quotient is the ordinary longitudinal response along any eigenaxis e of Σ_0, in particular for a symmetric texture making Σ_0 isotropic. Otherwise the conductivity metric is essential. The constant is independent of the electrical contrast. For h=0 the local range is preserved, and no positive-phase sign reversal can occur in this readout for width τ<sqrt(c). No optimal order lower bound for h² or protection at all τ is claimed.

## Proof

A constant shift in S shifts S_eff by the same scalar multiple of identity (change electric potential by that constant times the thermal potential). It suffices to consider S=τ s with 0≤s≤1. Let g_σ=e+∇u_σ be the scalar-channel gradient corrector for (possibly tensor-valued) σ and define λ=e·Σ_0 e=∥g_σ∥²_σ, where ∥v∥²_σ=∫σv·v. Let P_σ be the orthogonal projection onto affine-periodic gradient fields under this weighted norm and Q_σ=I−P_σ. The steady open-circuit solution has thermal field g minimizing
```
∫ k g·g + τ²∥Q_σ(sg)∥²_σ
```
over mean e plus periodic gradients; its electrical field is −τ P_σ(sg). Pair its divergence-free zero-mean electric current with g_σ as in the variable electrical theorem. The other integration-by-parts identity is ∫σg_σ·E=(Σ_0 e)·〈E〉 for any affine-periodic electrical field, hence
```
(Σ_0 e)·S_eff e / τ = ∫ σs g_σ·g .
```
Let v=g−g_σ, a periodic gradient of mean zero. Subtract stationarity for g_σ in the σ quadratic energy (times c) from that for g and test with v:
```
c(1−h)∥v∥²_σ ≤ c h∥g_σ∥_σ∥v∥_σ + τ²∥s g_σ∥_σ∥v∥_σ .
```
The pointwise Loewner prior makes the operator norm of σ^(−1/2)(k−cσ)σ^(−1/2) at most ch. The positive coupling term on the left was dropped and the right uses contractivity of Q_σ and |s|≤1. Define the normalized field-weighted fraction m=λ^(−1)∫s σg_σ·g_σ. Then ∥s g_σ∥²_σ≤λ m and 0≤m≤1. Cauchy–Schwarz in the exact cross readout gives
```
(Σ_0 e)·S_eff e/(τ λ) ≥ γ m − h sqrt(m)/(1−h)
                         ≥ − h²/[4γ(1−h)²].
```
The last step minimizes the quadratic in sqrt(m), allowing values outside [0,1] only to weaken the bound. Applying the same argument to S_+−S (electric-channel sign change followed by a uniform shift) proves the upper estimate. A stronger field-sensitive criterion follows from the first bound: the normalized readout relative to S_− cannot be negative when m≥[h/(γ(1−h))]². These conclusions use the same readout and weight throughout; they do not confuse a Euclidean component in a nonnormal anisotropic map with the metric quotient.

## Relation to real thermal laws and replay

The prior is on the **total open-circuit k in the prescribed linear constitutive model**. [Kim et al., Lorenz characterization](https://authors.library.caltech.edu/records/y38ad-c9008) illustrates separately the electronic and lattice thermal contributions. A measured or independently certified proportionality band would be needed to apply our result to a specific material; the bounds neither extract that band from Seebeck data nor show that a given material obeys it.

Run `python3 check.py | cmp - replay.txt`. It verifies the weighted projection and field-dependent inequality using rational finite models with electrical contrast up to 100. These are algebraic regressions, not measurements or evidence that the h² order is attained.
