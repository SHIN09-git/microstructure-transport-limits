# Two known differential diffusivity settings break the ideal slab/sphere gauge

Author self-check; not an experiment or claim about real electrodes with unknown phase behavior. The [exact zero-local-resistance geometry gauge](../bounded-diffusion-geometry-equivalence/README.md) and [finite common local resistance remedy](../bounded-diffusion-local-kinetic-uniqueness/README.md) apply to idealized bounded diffusion in the known kernel family of [Song–Bazant](https://doi.org/10.1149/2.023301jes). This note gives a separate remedy requiring **no** finite local series resistance: repeat the exact measurement after a known relative diffusivity intervention that differs between the two geometry families.

Suppose slab and sphere channels occupy the same geometry and active areas at two settings, with parallel common boundary concentration (or known conversion), no kinetic/double-layer term. Within each geometry family, diffusivity may vary across channels at the reference setting. Between settings it is multiplied by a **known constant** d_s for every sphere and d_l for every slab; these factors need not be due to temperature, but no composition, geometry, or area changes are allowed. Set a_s=sqrt(d_s), a_l=sqrt(d_l), r=a_l/a_s. Reference weighted diffusion-length measures are ν_s,ν_l, where τ=R/sqrt(D) and weight is sqrt(D) times active area as before. An ideal transfer determines the signed effective sphere measure, not the family measures separately.

**Result.** Two full exact transfers determine both reference weighted diffusion-length measures separately if r≠1. If r=1 the second measurement is a rescaling of the first and adds no family-separation information. The result identifies the prescribed weighted diffusion lengths, not unobserved per-particle (R,D) pairs when the reference D varies.

## Algebra and conditional robustness

Let D_b denote pushforward under τ↦bτ and L=2D_2−I. Reference effective measure E0=ν_s+Lν_l. Under the intervention, geometric τ scales by a_j^-1 and weight by a_j, so measured effective measure is a_s D_(1/a_s)ν_s + L a_l D_(1/a_l)ν_l. Pull it back to the sphere reference units by applying D_(a_s)/a_s; the result is E1=ν_s+L r D_(1/r)ν_l. Hence

    E1−E0 = L (r D_(1/r)−I) ν_l.

The dilation operators commute and are isometries in total variation on finite signed measures on (0,∞). L has bounded inverse on this whole space, since L=2D_2(I−D_(1/2)/2) and the inverse geometric series has operator norm ≤1. If r<1, then (rD_(1/r)−I)^(-1)=−∑_(k≥0) r^k D_(r^(-k)), with norm ≤1/(1−r). If r>1, factor out rD_(1/r) and invert I−D_r/r to get norm ≤1/(r−1). These series converge in total variation (individual recovered measures for exact model stay in their compact physical supports). Then ν_s=E0−Lν_l. This gives the *conditional on effective measures* estimate

    ||Δν_l||_TV ≤ (||ΔE0||_TV+||ΔE1||_TV)/|r−1|.

The prior step, extracting effective signed measures from finite-band noisy response, is ill-posed and this inequality does **not** convert raw spectrum uncertainty to trustworthy area calibration. In particular atomic effective measures can have large TV discrepancies from slightly moved atoms.

A simple special case is only needing total weighted slab area: E1(total)−E0(total)=(r−1)ν_l(total). This can be read from the coefficients of sqrt(s) without imaging a full signed measure (the unnormalized coefficient at the intervened setting must first be divided by a_s). Hence absolute precision is amplified as r approaches 1 even at the scalar level. A same-chemistry temperature perturbation scaling all diffusivities by the same known factor is r=1, so it cannot implement this remedy merely by changing bath temperature.

Run `python3 check.py | cmp - replay.txt`. Verifies exact effective reductions on the alias when r=1 and its detection with r≠1; integer area checks remain in the baseline note.
