# Shape-independent Robin PITT calibration under a certified boundary tube

Analytic note, author self-check. The [common-kinetics spherical model](../pitt-robin-common-kinetics-identifiability/README.md) showed that two leading Laplace coefficients can calibrate the diffusivity and reaction velocity from accessible area. Here the **same coefficient identities and explicit finite-transform error bounds hold for arbitrary smooth particle shapes**, including nonconvex ones, with uniform boundary-tube bounds. [Malifarge, Delobel and Delacourt](https://doi.org/10.1149/2.1591714jes) and [the three-dimensional electrode model of solid-state diffusion extraction](https://doi.org/10.1149/1945-7111/ae7cb8) motivate controlling shape rather than assuming a radius. This proof does not account for pore electrolyte, partial contact coatings, unknown internal accessibility, nonconstant diffusivity, volumetric reactions, or actual device limitations.

## Assumptions

Let Ω be the union of finitely many independent bounded particle domains, volume V, total accessible area A. On **the whole boundary** impose an instantaneous uniform unit concentration step in the reservoir, and the finite linear Robin flux k(1−u) into each particle, with one common k>0. Uniform scalar D>0 throughout all the particles. Normalize by active volume with equal equilibrium capacity per volume. Each inward boundary tube of width w>0 is regular and nonoverlapping within its own body and has |Δd(x)|≤K, with d inward distance to the boundary. For example a certified two-sided reach R0>w and absolute principal curvatures ≤1/R0 imply K≤(n−1)/(R0−w). The arguments below need the actual tube and Laplacian bounds, not convexity.

Let normalized total uptake current be i(t)=k[A−∫∂Ω u]/V. Put z=√s, W(z)=s ihat(s) for positive real s, and F=s uhat(s), where hats are Laplace transforms in t. Then
```
(-DΔ+z²) F=0,        D∂_n F+k F=k,       0≤F≤1,
W(z)=k (A−∫∂Ω F)/V .
```
The bounds on F follow from comparison against 0 and 1 with positive Robin coefficients. Under the tube assumptions,
```
W(z) = B0 − B1/z + O(z^(−2)),
B0=k A/V,      B1=k²(A/V)/sqrt(D).
```
Thus given an independent correct accessible area ratio g=A/V, the model still gives k=B0/g and D=[B0²/(g B1)]² without knowing any radius, size distribution, or particle shape. The result is not an inverse theorem for the shape itself.

## Comparison proof and explicit bound

Let
```
q_-=(sqrt(K²+4 z²/D)−K)/2,
q_+=(sqrt(K²+4 z²/D)+K)/2,
e_±=exp(−q_± w).
```
The two exponentials exp(−q_- d) and exp(q_-(d−w)) **both** are supersolutions in the tube, because |Δd|≤K gives z²−Dq_-²−DK q_-≥0. Similarly exp(−q_+ d) is a subsolution; subtracting an interior constant preserves this sign. At d=0 the outward normal derivative is minus the derivative in d. The lower barrier
```
F_-(d) = k [exp(−q_+ d)−e_+]/[Dq_+ + k(1−e_+)]
```
enforces the exact outer Robin value and is zero at d=w, hence is below F. The upper barrier
```
F_+(d) = [k+(Dq_-−k)e_-]/[Dq_-+k] * exp(−q_- d)
         + exp(q_-(d−w))
```
has positive coefficients, the same outer data and is ≥1 at d=w, hence lies above F. Standard coercive comparison on the tube with mixed Robin and Dirichlet boundaries suffices. In particular
```
k(1−e_+)/[Dq_+ + k(1−e_+)] ≤ F on ∂Ω
 ≤ min(1,[k+2Dq_- e_-]/[Dq_-+k]).
```
These rigorous inequalities are simultaneous for arbitrary constituent shapes satisfying the common geometry bounds.

For z≥2K√D the traces differ from k/(√D z) by at most
```
2k(k+D K)/(D z²) + 2 exp[−w (z/√D−K)] .
```
Indeed |Dq_±−√D z|≤DK, the low resulting denominator is ≥√D z/2, and changing from the simple exponential impedances to the tube traces costs at most e_+ and 2e_-, respectively. This gives the expansion after surface integration, with an explicit rate. If D∈[D_min,D_max], k≤k_max, and B0≤B0_max are independent priors, replace k,D in the bound by the monotone worst choices to get
```
E_z = B0_max [2k_max(k_max+D_max K)/(D_min z²)
             +2 exp(−w[z/√D_max−K])] ,
z≥2 K√D_max.
```
Then |W(z)−B0+B1/z|≤E_z. For possibly noisy transformed values, use the [two-transform construction](../pitt-robin-common-kinetics-identifiability/README.md): 2 W_obs(2z)−W_obs(z) and 2z[W_obs(2z)−W_obs(z)] estimate B0,B1. With sup time-domain current error ε the errors are bounded respectively by 2E_(2z)+E_z+3ε and 2z(E_(2z)+E_z)+4zε; unresolved start or tail contributions are separate. Geometry informs a conservative finite-z window, not whether an experiment is close to this PDE.

## Replay

`python3 check.py | cmp - replay.txt` tests the certified tube barriers against exact traces for a sphere and for a flat two-sided slab, two unequal curvatures and independent radius/thickness scales. Those are only sanity checks; the comparison proof covers all admitted tube geometries.
