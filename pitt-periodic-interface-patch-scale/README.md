# Same kinetic histogram, different PITT: an exact interface-patch scale law

Analytic note, author self-check. In the ideal linear Robin setting of the [patchy-rate calibration](../pitt-patchy-rate-tensor-design/README.md), two coatings can share rate values and accessible area yet differ in spatial arrangement. This note proves an exact monotonicity and a sharp scaling for uniform rescaling of a given periodic pattern. It is not an electrochemistry experiment, a guarantee about arbitrary rearrangements, or a proof that planar half-space geometry describes a porous electrode.

## Model and exact formula

Use constant scalar D in either a half-space or finite slab of thickness H with sealed back face, and a tangential periodic cell (take period 2π in each tangent direction so wavevectors ξ are integral). The positive surface step is spatially uniform outside; the interfacial rate k(x) is a bounded nonnegative periodic function, mean k0>0, and q=k−k0. Compare coatings k_m(x)=k(mx), m positive integer. Their histograms and mean rate are exactly equal. Use s=z²>0 as positive real Laplace variable and scale the transform by s. The Dirichlet-to-Neumann operator T_m at the active face, when restricted to the subperiod and pulled back to the original periodic x, has eigenvalues
```
t_m(ξ)=sqrt(D)*sqrt(z²+D m²|ξ|²)
```
for a half-space, and the same multiplied by tanh(H sqrt(z²+D m²|ξ|²)/sqrt D) for the sealed finite slab. The zero-mode eigenvalue t0 does not depend on m. The subperiod reduction follows from uniqueness and periodic translation of the boundary pattern. The face trace f solves (T_m+k)f=k; scaled total flux per area is W_m=<k(1−f)>=t0<f>. Denote the constant-coating value W0=t0 k0/(t0+k0), and g=t0/(t0+k0). Then
```
W0−W_m = g² <q,(T_m+k)^(-1) q> .
```
Indeed f−k0/(t0+k0) = g(T_m+k)^(-1)q. Taking the mean of that equation yields (t0+k0)<f−k0/(t0+k0)>+<q(f−k0/(t0+k0))>=0. This gives the identity for all coating contrasts in the stated model, not only small deviations from the mean.

Consequently if k is nonconstant, W_m(s) **strictly increases** with m at each s>0 and remains strictly below W0(s). The Fourier multiplier T_m grows with m on all nonzero modes. By the inverse quadratic variational principle <q,A^−1q>=sup_u[2<q,u>−<u,Au>], increasing T_m decreases the deficit. The decrease is strict because the optimizing u cannot be constant: A times a constant has nonzero mean unless that scalar is zero, but q is a nonzero mean-zero load. This argument compares rescalings of the same pattern and does not order arbitrary shapes with equal histograms or claim pointwise ordering in physical time.

## Sharp scale and joint early-time transition

For k_min≤k≤k_max (bounds may be essential and k_min=0), quadratic form comparison gives
```
Σ_(ξ≠0) |qhat(ξ)|²/(t_m(ξ)+k_max)
 ≤ (W0−W_m)/g²
 ≤ Σ_(ξ≠0) |qhat(ξ)|²/(t_m(ξ)+k_min).
```
At fixed s>0 and fixed H in the slab, m→∞ gives the same exact limit for both models:
```
m (W0−W_m) → (g²/D) Σ_(ξ≠0)|qhat(ξ)|²/|ξ|.
```
Indeed for ξ≠0, t_m/(m|ξ|)→D and the summed terms are dominated by a constant times |qhat|² at fixed s (the slab tanh multiplier has a fixed positive lower bound there). Thus the leading small-patch signal is a weighted spectral norm, not the surface variance alone.

In a joint z→∞ and m/z→a∈[0,∞), with H>0 fixed if applicable,
```
z (W0−W_m) → (1/sqrt D) Σ_(ξ≠0)|qhat(ξ)|² / sqrt(1+D a²|ξ|²).
```
Dominated convergence in the sandwich applies, and g→1. With fixed m, a=0 exposes the variance. For m/z→∞ the corresponding m-scaled limit is (1/D)Σ|qhat|²/|ξ|. The unscaled leading mean-rate signal has no information about the patch length, while the next correction can retain it depending on penetration depth relative to the lateral scale. A real instrument would require its own uncertainty model and assumptions about the active field and slab.

## Replay

`python3 check.py | cmp - replay.txt` computes finite Fourier sections for a one-mode positive coating. It checks the rigorous scalar-mode sandwich in each section, strict rescaling monotonicity, and the limiting coefficient. The proof, not the truncations, guarantees the continuum behavior.
