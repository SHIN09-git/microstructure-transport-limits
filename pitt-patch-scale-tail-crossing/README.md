# The same patch histogram changes the slowest PITT time, and transient currents can cross

Analytic note, author self-check. For the general Robin spectral forward framework see [Grebenkov (2019)](https://doi.org/10.1063/1.5115030). This is a finite-slab companion to the [positive-real Laplace patch scale result](../pitt-periodic-interface-patch-scale/README.md), and concerns the actual time-domain tail within the same ideal periodic model. Identical histograms and a rescaling of **one** pattern do not allow arbitrary ordering of measured currents.

## Principal time scale and real-time crossing

Take a periodic tangential cell, width H in normal direction, sealed back face, and positive-at-some-patch bounded rate k(x)≥0 at the front. Tangential period 2π, constant D>0, no interfacial capacity. Rescale k(x) to k(mx) for positive integer m, and use the original-size periodic cell after reducing subperiods. The generator in the pulled-back coordinates is the self-adjoint Robin operator with energy
```
E_m[u]=D∫(m² |∇_tan u|²+|∂_y u|²)+∫_(front) k(x)|u|² .
```
It has compact resolvent and a simple positive ground state. The first eigenvalue λ_m>0 is the infimum of the energy at unit L². If k is nonconstant and m increases, λ_m strictly increases: apply the Rayleigh principle using the new ground state, which cannot have zero tangential gradients. Otherwise it depends only on y; the nonconstant Robin condition would force both its front value and derivative to vanish, contradicting a nonzero eigenfunction. No k_min>0 is needed; a positive-average nonzero coating is enough for the initial state to relax.

The normalized remaining deficit under a uniform ideal step is Q_m(t)=<1,e^(−tL_m)1>/||1||² = Σ a_j exp(−λ_j t) with a_j≥0 and a_1>0. Current I_m=−Q'_m is positive and has leading exponential a_1 λ_m exp(−λ_m t). For m2>m1 the fine-pattern current is therefore strictly smaller than the coarse-pattern current at sufficiently late time, although their **total integrated charges are equal** (both deficits go from 1 to 0). Since the current difference is eventually strictly negative, it must have been positive at some earlier time. This is a strict crossover statement, not a proof of a unique crossing or a pointwise cumulative-order claim. It is consistent with larger fine-pattern Laplace current at all positive real s.

## Exact first correction in the fine-pattern limit

Let k0=<k>, q=k−k0. The homogeneous λ_* is the unique root
```
g(λ_*)=k0,   g(λ)=sqrt(D λ) tan(H sqrt(λ/D)),
0<λ_*<D π²/(4H²).
```
The homogeneous one-dimensional ground state is an admissible trial state, since its boundary energy only sees k0, so λ_m≤λ_*. For m sufficiently large and 0≤λ≤λ_* the nonzero Fourier symbols of the front Dirichlet-to-Neumann map at spectral value λ are positive:
```
T_m^+(ξ,−λ)=sqrt(D)*sqrt(Dm²|ξ|²−λ)
           *tanh((H/sqrt D) sqrt(Dm²|ξ|²−λ)),      ξ≠0.
```
The mean symbol is −g(λ), with no pole before λ_*. With P projection onto mean-zero, split the eigenfunction's boundary trace into mean a and remainder w. Its Robin boundary equations become
```
(k0−g(λ))a+<q,w>=0,
(T_m^+(−λ)+ P k P) w=−a q .
```
The second operator is strictly coercive; a nonzero trace cannot have a=0. Thus at λ_m,
```
g(λ_*)−g(λ_m)
  = <q, (T_m^+(−λ_m)+ P k P)^(-1) q>.
```
Comparison against k_min and k_max, followed by dominated convergence on ξ≠0, yields uniformly on λ≤λ_* that m times the right side tends to (1/D)Σ|qhat(ξ)|²/|ξ|. The uniformity follows for each fixed ξ from the display and for tails by a lower bound c m|ξ|. In particular λ_m→λ_*. The derivative g'(λ_*)>0, so
```
m(λ_*−λ_m) → [1/(D g'(λ_*))] Σ_(ξ≠0)|qhat(ξ)|²/|ξ|.
```
Thus the same inverse-wave-number pattern quantity that controls positive-real flux also sets the leading error in the slowest finite-cell diffusion time. This is for rescaled periodic patterns on a slab, not arbitrary cell morphology. H and D are held fixed in this limit.

## Replay

`python3 check.py | cmp - replay.txt` checks the monotonic eigenvalue and asymptotic constant using finite Fourier sections for a positive one-mode kinetic coating, with an independently bracketed homogeneous root. The infinite slab spectral proof above does not rely on these finite sections.
