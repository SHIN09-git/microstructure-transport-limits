# Seebeck reversal tolerates small, spatially arbitrary changes in electrical conductivity

Research note, author checked, not peer reviewed. This is the same linear periodic open-circuit model as the [isotropic reversal theorem](../isotropic-seebeck-reversal/README.md), now allowing a nonconstant scalar electrical conductivity σ. It does not assume that σ and k are statistically correlated. The perturbation ratio below is a sufficient existence constant, not a numerical material specification.

For d=2 or 3, let 1≤k≤1+h, 1≤σ≤1+j and 0≤S=τ s≤τ with 0<τ≤τ_0 and h+j small. For any axis e the effective longitudinal coefficient satisfies
```
max{−e^T S_eff e,0} ≤ Cτ exp(−c/(h+j)).
```
Moreover the target geometry in the isotropic theorem can be chosen so that there are fixed c_*>0 and C>0 with the following property: for **every** measurable scalar σ satisfying 1≤σ≤1+c_*h, the same positive local thermopower assignment still gives e^T S_eff e≤−c τ exp(−C/h) for all unit e simultaneously. If σ respects the square/cubic symmetry, the effective tensors are again exactly isotropic; if it does not, only negativity of the Euclidean quadratic form is asserted. No claim that σ can vary by an arbitrary O(1) amount, or by general tensor perturbations, is made.

## Exact open-circuit representation

Use the local energy σ|E+τ s g|²+k|g|², with thermal mean e prescribed and with the affine and periodic parts of the electric potential varied (zero average electric current). Let P_σ project onto affine-periodic gradient fields in the σ-weighted L² space and Q_σ=I−P_σ. Then the thermal minimizer g_τ minimizes
```
∫k|g|² + τ²∥Q_σ(sg)∥²_σ
```
over e plus periodic gradients. For the scalar electrical medium σ alone, let v_e be the scalar gradient corrector with **mean electrical current e**. This means its affine gradient is Σ_0^(-1)e, where Σ_0 is the uncoupled effective electric tensor. The corrector's current is divergence-free. Pair the actual zero-mean divergence-free electrical current with v_e: the pairing vanishes, and the pure constituent term ∫σ v_e·E is e·〈E〉 by integration by parts. Thus exactly
```
e^T S_eff e = τ ∫σ s v_e·g_τ .
```
This expression accounts for the change of electrical loading; replacing v_e by the gradient e generally would not.

Let g_0 be the thermal scalar corrector of k alone with affine gradient e. Subtract the two thermal optimality equations and test with g_τ−g_0. Since Q_σ is contractive in weighted L², k≥1 and σ≤1+j, this yields
```
∥g_τ−g_0∥_2 ≤ τ²(1+j) ∥s g_0∥_2 .
```
The identity for a common S shift also remains exact because the transformation E↦E+c g works inside the original σ-weighted local square.

## Universal small-contrast upper bound

For any scalar a between 1 and 1+ε, the periodic Helmholtz estimate as in the weak-contrast theorem gives, for p≥2 with Cpε small, an L^p bound C p ε on the difference between the scalar corrector and its imposed affine gradient (times the norm of that gradient). Since I≤Σ_0≤(1+j)I, its inverse sends e to within j of e, with norm at most 1. Thus for p=c_0/(h+j) and sufficiently small c_0, both ∥v_e−e∥_p and ∥g_0−e∥_p can be made ≤1/16. Constants are uniform in e. The degenerate h+j=0 follows directly by the projection of the constant phase conductivities, as in the previous note.

Let B be where either deviation exceeds 1/4. Markov gives |B|≤2·4^(−p), and Hölder gives ∫_B (|v_e|²+|g_0|²)≤C exp(−c/(h+j)), denoted C E. In the complement, v_e·g_0≥1−1/2−1/16>1/4 and both fields are bounded. With a_s=∫s and σ between one and two, obtain
```
∫σs v_e·g_0≥a_s/4−C E,
∥σs v_e∥²_2 + ∥s g_0∥²_2 ≤C(a_s+E).
```
The exact thermal perturbation estimate changes the first expression by at most C τ²(a_s+E). Taking fixed τ_0 small enough leaves a nonnegative coefficient of a_s, proving the bound. In particular it retains the additional necessary condition a_s≤C E for any sign reversal.

## Robust lower example

Use a finite symmetric thermal geometry and target T from the isotropic construction, with m_T=|T|≥exp(−C_0/h), and for every unit e
```
∫_T e·g_0≤−0.2 m_T,   ∥g_0 1_T∥_2≤2 sqrt(m_T).
```
The all-direction assertions follow by the same chamber argument or because the relevant linear functional matrix and the local thermal energy quadratic form commute with the signed-permutation group. Now for arbitrary σ∈[1,1+c_* h], the preceding scalar estimate at p=1/h gives ∥v_e−e∥_p≤C c_* provided c_* is small; this includes the shift in affine gradient. Hölder on T yields
```
∥(v_e−e)1_T∥_2 ≤ C c_* sqrt(m_T) m_T^(−h)
                 ≤ C c_* exp(C_0) sqrt(m_T).
```
Since |σ−1|≤c_*h, the identical estimate up to a fixed factor holds for (σv_e−e) restricted to T. Choose c_* so this norm is ≤sqrt(m_T)/40. Then ∫_T σv_e·g_0≤−0.15 m_T. Taking s=1_T in the perturbation bound gives ∥g_τ−g_0∥_2≤C τ² sqrt(m_T), and the norm of σv_e on T is ≤(1+1/40)sqrt(m_T). This retains ≤−0.1 m_T for suitably small fixed τ. Finally use initial coefficient (τ/2)1_T and shift every S by τ m_T/100, leaving all local values positive and below τ and preserving a negative macroscopic margin. All estimates were simultaneous in e; no symmetry of σ or volume of its perturbation support was used. If σ is symmetric under the same signed-permutation group, the exact symmetry argument in the preceding note makes each effective tensor isotropic.

## Reproduction and practical caution

Run `python3 check.py | cmp - replay.txt`. The replay checks the weighted open-circuit projection identity and the target perturbation estimate on exact finite-dimensional rational examples; no engineering property is inferred from the replay. The admissible coefficient c_* is reduced by exp(C_0), where C_0 comes from the hierarchy. This is a mathematical robustness statement, not evidence of tolerance at a useful electrical contrast.
