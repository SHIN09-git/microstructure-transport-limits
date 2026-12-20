# Exact transmissive–reflective ambiguity in parallel planar diffusion spectra

Research note, author checked, not peer reviewed. [Song and Bazant's distribution-of-diffusion-times framework](https://doi.org/10.1103/PhysRevLett.120.116001) represents parallel finite diffusion paths by weighted diffusion-time spectra (their Table I compares the kernels). We examine one particular inverse question: are the two boundary-type populations identifiable if both may occur? This is an ideal planar mixed-boundary submodel with compact diffusion-time support and known linear admittance normalization. It is not a replication of an electrode, a claim about spherical or reaction–diffusion kernels, or an assertion that instruments can switch a hidden boundary type.

For t=sτ with diffusion time τ>0 and complex Laplace frequency s, normalized **admittances** are
```
T(t)=sqrt(t) coth(sqrt(t))  (transmissive far boundary),
B(t)=sqrt(t) tanh(sqrt(t))  (reflective/blocking far boundary).
```
For example these are the two incoming fluxes −f'(0) solving f''=t f on [0,1] with f(0)=1 and respectively f(1)=0 or f'(1)=0. Weights incorporate the branch conductance factors; their mass is not generally the number fraction of physical particles. Let positive measures μ_T,μ_B be supported on the known time interval [a,b], with 0<a≤b<∞. The total data are ∫T(sτ)dμ_T+∫B(sτ)dμ_B. Exact noiseless data on any nontrivial open frequency interval determine **exactly** the signed effective measure
```
ν = μ_T + D_4 μ_B − μ_B,
```
where D_4 pushes time τ to 4τ. Thus the boundary-type reconstruction is unique for b<4a and generally nonunique for b>4a, even when each population's total weight is independently fixed. At equality b=4a the only possible ambiguity is a single endpoint exchange, excluded by either a known total weight or a no-atom condition on the blocking population. No finite-frequency noise tolerance is claimed.

## 1. Kernel identity and exact spectral information

With z=sqrt(t), the double-angle formula gives 2coth(2z)=coth(z)+tanh(z), hence
```
T(4t) = T(t)+B(t).
```
The minus sign in ν therefore belongs to the original blocking time, while the plus sign belongs to its dilated time. The atom exchange `(T at 4τ) ↔ (T at τ)+(B at τ)` preserves the entire parallel admittance curve, and consequently its reciprocal impedance where defined. Both alternatives have nonnegative weights; this is not just a formal cancellation allowing negative physical branches.

The map ν↦∫T(sτ)dν is injective on signed finite measures supported on a compact positive interval. Its expansion at zero follows from the classical coth partial fractions:
```
T(t)=1+2 Σ_(n≥1) t/(t+π² n²).
```
For |t|<π² the coefficient of every positive power t^k is `2(−1)^(k−1)π^(-2k) Σ n^(-2k)`, nonzero; the constant coefficient is one. The branch-independent meromorphic expression in t gives the Taylor series needed for measures supported in [a,4b], and a common analytic region joining any positive imaginary open frequency interval to zero (all poles are negative real). By the identity theorem exact agreement on that interval gives all moments of the signed difference zero. Polynomial density on the compact time support then forces the signed measures equal. This is structural identifiability, not a numerically stable continuation from noisy measured data.

## 2. Sharp support threshold and identifiable weighted quantities

For two competing decompositions put σ=μ_B−μ'_B. Their data are equal precisely when
```
μ_T−μ'_T = σ−D_4σ.
```
Outside [a,b] the two undilated differences vanish, so D_4σ outside [a,b] vanishes, which means σ is supported on [a,b/4]. If b<4a this is empty, and the two distributions coincide. The data can then formally recover μ_B by restricting ν to [4a,4b] and scaling back; μ_T follows by subtraction. If b=4a, σ may only be an atom at a, and this one atom is forbidden if its total mass must be zero or if both μ_B are non-atomic. If b>4a, choose two distinct times u,v in [a,b/4]. The two mixtures
```
(μ_T,μ_B) = (δ_(4u)+δ_v, δ_v),
(μ'_T,μ'_B) = (δ_u+δ_(4v), δ_u)
```
both give ν=δ_(4u)+δ_(4v), with precisely the same weights 2 and 1 in the two respective populations. Smooth positive packets supported around u and v and their dilates give the same construction without atoms by linearity; common background measures may be added to both models.

For bounded continuous functions f_T,f_B on [a,b], the linear feature `∫f_T dμ_T+∫f_B dμ_B` is determined throughout the unrestricted positive class exactly when
```
f_B(τ)=f_T(4τ)−f_T(τ)   for every τ∈[a,b/4]
```
(the condition is vacuous for b<4a). Sufficiency follows from the difference characterization; necessity uses the positive atom exchange. If the total blocking weight is prescribed, replace exact equality by a common constant discrepancy on that interval; the two-time exchange proves necessity and zero mass of σ proves sufficiency within a class allowing these exchanges. In particular DC identifies the transmissive weight, but not the blocking weight in general; the weighted sum of both square-root-time moments is invariant because sqrt(4τ)−sqrt(τ)=sqrt(τ). Ordinary population counts are not inferred.

## 3. An ideal complementary boundary observation

If a second experiment could exchange the two far-boundary labels for the **same** normalized time measures, its own effective signed measure would be `ν'=μ_B+D_4 μ_T−μ_T`. Then `ν+ν'=D_4(μ_T+μ_B)` gives the pooled measure directly. The signed contrast is recovered through
```
ν−ν'=(2 I−D_4)(μ_T−μ_B),
(2 I−D_4)^(-1)=(1/2) Σ_(j≥0) (D_4/2)^j.
```
The inverse converges in total variation on finite signed measures on (0,∞), since D_4 preserves total variation. This is a measure-algebra comparison conditional on actually having decoded ν and ν'; it does not stabilize the prior analytic spectral inversion or justify such switching in a given cell.

## Replay

Run `python3 check.py | cmp - replay.txt`. It checks the exact double-angle identity in rational hyperbolic coordinates, positive equal-weight examples, the range cutoff, and a finite Neumann telescope. No priors or independent physical replications are attributed to the cited experiments.
