# A single graphite size table gives an eleven-fold PITT model diagnostic

Published-input synthetic replay, author self-check. [Malifarge, Delobel and Delacourt (2017), Table I](https://doi.org/10.1149/2.1591714jes) give an acoustically measured radius histogram for their graphite electrode and account for it in their P2D fitting. We reuse the printed radius/volume fractions only. No current–time file, transport coefficient, area measurement, or suppressed fit residual from that study was accessed. This is the [ideal Dirichlet isolated-sphere model](../pitt-polydisperse-identifiability/README.md); it does not re-fit the experiments or imply a factor eleven bias in their P2D results. A [2026 single-particle study on NMC622](https://doi.org/10.1149/1945-7111/ae6e9a) separately discusses size dependence beyond ideal common-D spheres; the present replay is not a fit to those polycrystalline particles either.

## Three different one-radius summaries of the same exact curve

Let p_j be volume fractions, R_j the radii, and D the (hypothetical) common diffusivity. In this model the same normalized deficit Q supplies three inequivalent one-radius matches if an analyst fixes R_ref:
```
early square-root uptake: D_early/D = (R_ref Σ_j p_j/R_j)^2;
matching ∫_0^∞ Q(t) dt:  D_integral/D = R_ref²/(Σ_j p_j R_j²);
ultimate log deficit:    D_tail/D = R_ref²/(R_max)^2 .
```
The first is the short-time area law, the second follows from ∫ Q_R(t)dt=R²/(15D) (integrate the positive spherical eigenmode weights), and the tail arises from the slowest spherical eigenmode of the largest radius class. Their early/tail ratio is (R_max Σ p_j/R_j)^2, **independent of the one reference radius** or the absolute value of D. From the literal Table I:
- Area-equivalent radius (reciprocal of the volume-weighted inverse-radius mean) 10.53230 μm, with sphere-model surface/solid-volume ratio 284,838 m⁻¹.
- RMS radius 14.28833 μm, maximum represented radius 36.2 μm with 0.006 active volume weight.
- If choosing the area-equivalent reference radius, the three results are D, 0.5433553 D, and 0.08465048 D; early/tail ratio 11.81328. A single radius cannot align all three curve functionals.
- The paper prints 19.1 μm in the eighth cell between 25.5 and 32.6 μm; use it literally. Replacing that one value by a **hypothetical** 29.1 μm changes the early/tail ratio to 11.73283. No correction to the source is asserted without raw acoustic data.

## How late is the asymptotic tail?

Put u=t D/R_max². Then Q is a weighted sum of exponentials exp(−λ_jn u), λ_jn=π² n²(R_max/R_j)². Its instantaneous log slope −∂_u log Q = E_u λ_jn under the exponentially tilted weights, and it decreases strictly because its derivative is −Var_u λ_jn. At u=0.25 the literal histogram model retains Q≈7.91359×10⁻⁴ yet has a local slope still 1.38710 times the ultimate value. At u=1 it retains Q≈2.20231×10⁻⁷ and is still 1.03357 times the ultimate slope. These deficits are fractions of the ideal step capacity, not absolute current or an experimental acquisition cutoff.

As a conservative analytic bracket, let a_0=6p_max/π² be the total coefficient of the slowest line, with p_max the sum of the weights of the largest represented radius and g=λ_second−λ_min>0. For u≥1/g the excess slope is at most (1/a_0−1)g exp(−g u), because x exp(−x u) decreases for x≥g. The source histogram gives g≈2.30015 and a strict sufficient time u≥3.80790 for ≤1% relative slope error. This is a conservative guarantee, not the earliest such time; numerical slope samples and the bound are distinguished. The largest represented size need not be the true physical maximum if the acoustic histogram is incomplete.

## Reproduce

`python3 check.py | cmp - replay.txt` preserves the source table in readable form. It also checks finite series truncation via an explicit exponential tail estimate; no actual PITT data are embedded.
