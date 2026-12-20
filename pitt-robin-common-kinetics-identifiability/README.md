# Finite-kinetics PITT: common reaction rate and diffusivity in a polydisperse sphere population

Analytic note, author self-check. [Li et al.](https://doi.org/10.1016/j.electacta.2012.04.050) solve the finite-interfacial-kinetics spherical forward problem for identical particles, and [Malifarge, Delobel and Delacourt](https://doi.org/10.1149/2.1591714jes) explicitly consider particle-size distribution and porous-electrode effects. The exercise here is instead to identify which parameters are determined by the **exact ideal ensemble** when the radius law is completely unknown, and to give a finite-transform error certificate for two material coefficients. Use independent spheres of radii in a compact positive interval and a common D>0 and reaction velocity k>0. The Robin flux is k times the small concentration gap to one fixed reservoir step. Normalization gives active-volume weights when particle specific capacity is uniform. Finite pore transport, Ohmic drop, phase change, material heterogeneity, interfacial capacity and unknown accessible area are not covered. No chemical measurement was made.

## Large-positive-real Laplace form

For each sphere write λ=√D/R, a=k/√D, so the inverse diffusion time is λ² and its Biot number is a/λ. Let i(t) be normalized volume-averaged uptake current, and s its positive-real Laplace variable. At z=√s define W(z)=s ∫_0^∞ i(t) exp(−s t) dt (s times the ordinary Laplace transform). For the probability distribution P of λ in active volume,
```
W(z) = 3a E λ − 3a² E [λ/(z+a−λ+δ(z,λ))],
δ(z,λ) = z[coth(z/λ)−1].
```
Indeed the Laplace-transformed radial solution is a constant times sinh(√(s/D) r)/r. Its logarithmic normal derivative at the particle surface times D is √D[z coth(z/λ)−λ]. Impose the Robin boundary to get the Laplace surface concentration, and multiply the reservoir-surface gap by the surface-to-volume prefactor 3k/R. This yields the formula; no inversion of measured impedance is assumed. The physical square-root branch is positive at positive real s.

If λ belongs to a compact positive interval and a is finite, δ is uniformly exponentially small for large z. Therefore the entire algebraic asymptotic expansion in 1/z is that of a Stieltjes transform in the shifted **curvature** variable b=a−λ:
```
W(z) = B0 − B1/z + 3a² E[λ(a−λ)]/z² − …,
B0=3a Eλ, B1=3a² Eλ .
```
Exact W for all large positive z determines a=B1/B0. The successive coefficients then determine all moments of the weighted measure λ P(dλ) in b=a−λ. That compact moment problem is determinate (polynomial approximation of continuous functions); undo b=a−λ and divide by λ to obtain the original active-volume distribution P. A fixed nonzero open time interval in the exact transient also determines the rest by analyticity of the linear diffusion response for t>0; there is no claim of stable continuation or stable recovery of all asymptotic coefficients.

Without a separate geometric scale, R↦cR, D↦c²D, k↦c k keeps both a and λ fixed and preserves the full normalized transient. If independently measured accessible area per active volume is g=A/V=3E(1/R), then
```
k=B0/g,       sqrt(D)=B0²/(B1 g) .
```
These use only the first two transform coefficients, not a full particle-size inversion. For common finite k the initial current is B0, rather than the divergent Dirichlet ideal. Independent area acquired with a different probe must actually represent the electrochemically accessible interface for this inference; total BET area alone need not do so.

## Finite-transform noise certificate

This version uses two Laplace-weighted integrals rather than extracting arbitrarily high asymptotic moments. Suppose λ≤λ_max and |a−λ|≤M with a known prior bound B1≤B1_max. Let z>M and write
```
D_z = 2z/(exp(2z/λ_max)−1),
E_z = B1_max(M+D_z)/[z(z−M)] .
```
Since 0≤δ≤D_z and z+a−λ+δ≥z−M, one has |W(z)−B0+B1/z|≤E_z. If normalized current has uniform absolute time-domain error ≤ε, each W(z) has absolute error ≤ε by normalization of s e^(−st). When the time window ends at T, a missing late tail can additionally be bounded by exp(−sT) times any valid sup bound on the true current; this is separate from early-time window truncation. For the measured W_obs define
```
B0hat=2 W_obs(2z)−W_obs(z),      |B0hat−B0|≤2E_(2z)+E_z+3ε ;
B1hat=2z[W_obs(2z)−W_obs(z)],    |B1hat−B1|≤2z(E_(2z)+E_z)+4zε .
```
Use positive interval division and squaring with the independent bounded-area readout to certify k and D. The Dirichlet model from the [preceding note](../pitt-polydisperse-identifiability/README.md) has a different small-time scaling and cannot be substituted into this estimate. When a local Laplace window misses the initial response, those lost measurements are not covered by the uniform error statement.

## Reproduce

Run `python3 check.py | cmp - replay.txt`. The synthetic checks compare the exact transformed Robin signal with the finite-z intervals for heterogeneous radii and known common k,D. The moment-identification theorem is analytic; the replay does not claim a well-conditioned inversion of a real size histogram.
