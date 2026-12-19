# Three temporal Laplace bands identify a stratified electrical layer; two do not

Research note with author-side checks, not peer reviewed. This is an exact identifiability theorem for a half-space stratified flat electrical model. A temporal band here comprises the **entire spatial modal admittance curve** at one real temporal Laplace parameter. It is not three spatial probes or three ordinary harmonic AC measurements. This extends the [earlier constant-layer analysis](../surface-admittance-depth/README.md); it also proves exact non-identifiability for arbitrary finite selections of modes across those three bands. no data from the [Onsager et al. specimens](https://doi.org/10.1002/aelm.202400848) are inverted. Their electrical-vs-microscopy thickness mismatch motivates a depth question but does not verify this model or its acquisition assumptions.

## Setup and statement

Let normal and tangential conductivity σ_n(z),σ_t(z), and a common scalar nondispersive permittivity ε(z), be positive, bounded and Lipschitz on z≥0, with positive lower bounds. The variant with all three s_j positive follows by using s_0 as reference and subtracting s_0 ε after recovery. Assume the orientation sign of σ_t−σ_n is known everywhere and its absolute value is at least γ>0. Let
```
N_s=σ_n+sε,        T_s=σ_t+sε
```
for a **real nonnegative Laplace parameter** s, as would be available from ideal time-domain transient response transformed to s. For a lateral Fourier wave number k>0, observe the normalized boundary-potential problem (N_s u')'=k² T_s u, u(0)=1, decaying into the material, and Y_s(k)=−N_s(0)u'(0).

Then three fixed parameters 0=s_0<s_1<s_2, with each full exact function Y_s(k) observed for k>0, uniquely identify the three physical profiles. The synchronization step is locally Lipschitz on bounded resistance-depth intervals if the already recovered string coefficient functions are perturbed in supremum norm within the stated prior class. This does not assert stability of obtaining those functions from raw admittance. Two distinct fixed s values are insufficient even with smooth profiles, known orientation and the same known homogeneous far substrate.

## Recovering three separate strings, then registering them

At each s introduce r_s(z)=∫₀^z dz'/N_s(z'). Write a_s(r_s(z))=T_s(z)N_s(z) and v(r_s(z))=u(z). Then −v''=−k² a_s v and Y_s(k)=−v'(0). The effective scalar density a_s is positive uniformly bounded on the resistance half-line. In the normalization of [Eckhardt–Kostenko, equation 5.1 and Theorem 6.1](https://arxiv.org/abs/1409.0139), a classical nonnegative string has spectral Weyl function m(−k²)=Y_s(k)/k²; the data on the negative spectral axis determine that analytic function and its string measure by the classical Krein uniqueness theorem (also a special case of their theorem). Thus a_s is recovered in its **own** resistance coordinate. No new string inverse theorem or numerical algorithm for that severe inverse step is claimed.

Use r=r_0 as the independent variable and let R_j(r)=r_(s_j)(z(r)) for j=1,2. At a candidate r and candidate values R₁,R₂, evaluate P₀=a₀(r), P_j=a_(s_j)(R_j). Define
```
D_j=(P_j−P₀)/s_j,
ε²=(D₂−D₁)/(s₂−s₁),
S=σ_n+σ_t=(D₁−s₁ ε²)/ε .
```
The two roots of x²−S x+P₀=0 are σ_n and σ_t; use the known orientation to select σ_n. Their sum/product come directly from the polynomial (σ_n+sε)(σ_t+sε). Advance the profiles by
```
R_j' = σ_n/(σ_n+s_j ε),  R_j(0)=0,
z' = σ_n,               z(0)=0.
```
The physically valid solutions lie in the positive region with a strictly separated root; the algebra there is locally Lipschitz and supplies a unique ODE trajectory, and physical consistency of the data supplies existence. More explicitly, for any two prior-valid trajectories, square-root differences for ε and the conductivity gap are divided by sums of square roots bounded below, and the ratios have denominators bounded below. On r∈[0,R], both s_j-resistance arguments lie in [0,R]. Uniform Lipschitz bounds on recovered a_s and these algebraic comparisons give a Gronwall estimate
```
sup_(r≤R) (|ΔR₁|+|ΔR₂|+|Δz|) ≤ C_R max_j||Δa_(s_j)||_{∞,[0,R]} .
```
The profiles at registered resistance locations satisfy the same type of estimate, and comparison at common physical depths follows from the uniformly positive lower bound for z' and the profile Lipschitz bounds. All constants are conditional on the geometric constitutive priors, including the sign and gap. This is not a stability statement for finite spatial sampling, frequency dispersion, different tangential/normal permittivities, or raw noisy admittance.

## Why two whole curves are still insufficient

For a concrete example at s=0 and s=1, use σ_nσ_t=10, and choose any smooth ε(z) taking values in [2,3], equal to 3 outside a bounded interval. Let σ_n<σ_t be the roots with product 10 and sum 30/ε−ε. The roots stay positive and separated. Then a₀≡10 and a₁≡40, in their respective string coordinates, for every choice of ε profile; so the two whole curves are identical. All specimens return to the same known substrate σ_n=2,σ_t=5,ε=3. The third string at s=2 has density 70+2ε(z)², which is not constant if ε varies.

The construction works for any two prescribed distinct nonnegative parameters s_a<s_b. Shift the conductivity variables by s_a ε, fix their product at the baseline value, and require their product after adding (s_b−s_a)ε to both to equal the second baseline product. This fixes the sum as a function of a freely varied ε. Near an oriented positive separated baseline both conductivity roots vary smoothly, their orientation persists after subtracting s_a ε, and an arbitrarily small compactly supported ε perturbation suffices. Exact equality holds at all k, not just a finite measurement subset.

Conversely, with anisotropic permittivities the common scalar ε identity can fail: the familiar depth-change gauge scales the normal and tangential coefficients, including their corresponding permittivities, in opposite ways. Even with scalar ε, orientation swapping in a piecewise layered matched medium can be invisible, as described in the earlier constant-layer companion; we do not infer orientation without the prior.

## Finite spatial modes do not suffice, even across the three temporal bands

Fix any finite list of distinct (s,k) observations using at most three distinct s values, k>0, at a homogeneous far-substrate baseline n=σ_n,t=σ_t,e=ε with n≠t. There are nonconstant smooth profiles, retaining known orientation and the same far substrate, giving every one of these exact readings. One can hide a selected small permittivity variation in a prescribed bounded depth interval and compensate only in a separate open depth interval.

The variational admittance is the minimum of ∫[N_s |u'|²+k² T_s |u|²] with boundary amplitude one and decaying finite-energy u. Differentiation of this coercive minimum at a homogeneous baseline (the solution term cancels) gives the linearization
```
δY_s(k) = k² ∫ exp(−2k q_s z)
             [q_s² δσ_n + δσ_t + s(q_s²+1) δε] dz,
q_s²=(t+s e)/(n+s e).
```
On an arbitrary open auxiliary depth interval, this finite family of linear functionals on smooth compactly supported perturbation triples is independent. Indeed any dependency would give a finite linear combination of vector exponentials vanishing on the interval. Distinct decay rates separate by ordinary exponential independence. Within a coincident-rate group, each s occurs at most once; after multiplication by n+s e the vector weights are (t+s e,n+s e,s(t+n+2s e)). The first two components span the evaluations of 1 and s because t≠n and e>0; the third adds a nonzero quadratic term. Vandermonde independence proves the claim for groups of at most three, including exact rate collisions. The same argument holds at more temporal parameters if no decay-rate group has more than three.

Choose finitely many auxiliary perturbation directions spanning these measurement differentials. Turning on one independently prescribed, disjointly supported permittivity perturbation gives, by the finite-dimensional implicit function theorem, nearby auxiliary coefficients that exactly keep every reading fixed. Smooth coefficient dependence follows from the coercive scalar boundary problem, with the boundary value held fixed. For sufficiently small changes positivity and the orientation gap persist and no perturbation touches the homogeneous far substrate. The perturbation in the target interval cannot be erased by the compensation elsewhere. This is a local finite-data obstruction, not a counting argument or a claim about parameterized constant layers. A deterministic finite adaptive choice of modes makes the same selections on such a pair when the pair is constructed from its finite baseline path; no randomness-uniform statement is made.

## A separate obstruction to raw-data conditioning at depth

For two strings agreeing above resistance depth R, with common positive lower density bound a_*>0, their normalized decaying solutions obey 0<v_i(r)≤exp(−k√a_* r) by the scalar maximum principle. Their Wronskian identity gives
```
|Y₁(k)−Y₂(k)|/k ≤ ||a₁−a₂||∞ exp(−2k√a_* R)/(2√a_*) .
```
This bound follows by integrating the density difference against v₁v₂; it gives exact exponential shielding for k bounded away from zero, not uniform exponential shielding as k→0. Spatial-frequency range, temporal observability, and length priors must be addressed separately in any physical test.

## Reproduction

Run `python3 check.py | cmp - replay.txt`. The rational check uses an exactly synchronized positive profile whose string densities are quadratic on a finite segment and can be continued constantly beyond it, verifies the registered physical depth values and the two-band invisibility algebra. It is not a numeric inverse-string routine or experimental result.
