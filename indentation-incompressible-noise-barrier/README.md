# Near-incompressible indentation: an absolute lateral-noise barrier

Author-self-checked stage for a frictionless fixed-area quasistatic isotropic half-space and calibrated lateral compliance. The established lateral observable is discussed by [Fadil, Jelagin and Larsson](https://doi.org/10.1007/s11340-017-0342-7). The new obstruction retains exact normal transfer, positive relaxation spectra, and the individually known four bulk and shear plateaux. This is not instrument calibration, finite-specimen analysis, or a statistical white-noise result.

**Result.** Fix a factor Q>1. There are pairs with identical complete normal transfer N and identical instantaneous and relaxed bulk and shear plateaux. Their shear is uniformly O(ε) from 1 and their lateral compliance traces differ by O(ε) over all Re s≥0. Yet one bulk modulus exceeds Q times the other at a fixed positive Laplace evaluation s determined by Q, for sufficiently small ε. A common recorded lateral signal may lie within absolute error ε for both materials, irrespective of the number of frequency evaluations in that error model.

## Construction and signs

Fix p>0, L=1+1/p and t>L, put r=1+ε, a=1−pε and f_u(s)=(s+ur)/(s+u). Define

    N=f_1 f_t,
    A_1=a f_1,   A_2=a f_t,                                 G_i=1/A_i,
    B_1=pε f_1(s)(s+tL)/(s+t),   B_2=pε f_t(s)(s+L)/(s+1),
    H_i=1/B_i,                                              K_i=H_i−G_i/3.

These obey N=A_i+B_i by f_u−a=pε(s+uL)/(s+u). The normal modulus is 4/N and the calibrated lateral observable is B_i. The common plateaux are

    G∞=1/a, G0=1/(ar), K∞=1/(pε)−1/(3a), K0=1/(pεrL)−1/(3ar).

For sufficiently small ε they are strictly positive, with positive endpoint Poisson ratios that tend to 1/2. Both shear moduli are Maxwell with positive increments, by direct pole residues. The B_i have Stieltjes interlacing (in ordered positive pole-zero rates) 1<r<t<tL and 1<L<t<tr, so H_i are Maxwell with positive increments. They share a pole with G_i respectively at −r and −tr. At those poles the magnitudes of the negative H residues are (t−r)/[p(tL−r)] and t(tr−1)/[p(tr−L)]; each has a strictly positive limit. The magnitudes of the corresponding G residues are ε/a and tε/a, which vanish. Thus the shared bulk residues are negative for small ε, the unshared residues inherit their H sign, and the bulk spectra are positive. This does not use merely real positive moduli.

## Information and upper-conditioning counterpart

For Re s≥0, |u/(s+u)|≤1. Hence |B_1−B_2|=|A_2−A_1|≤2aε and the shear transforms tend uniformly to 1. For each fixed positive s,

    K_2(s)/K_1(s) → (s+1)(s+tL)/[(s+L)(s+t)].

Choose L>Q and take s=√t with a sufficiently large fixed t; this limit tends to L as t increases. After fixing t, sufficiently small ε yields ratio >Q. If Q>(1+δ)/(1−δ) then the two positive bulk values have disjoint relative δ neighborhoods. The observed lateral function halfway between the two true functions lies within absolute aε at every frequency, so the same input cannot guarantee δ-relative accuracy for both; it also bounds two-point worst-case randomized success by 1/2 in the stated deterministic error model.

Conversely, if |N−B|≥c>0 and c_1 ε≤|B|≤c_2 ε at the evaluation point, exact N and absolute lateral uncertainty σ≪ε give shear error O(σ), and relative bulk error O(σ/ε). Indeed G=1/(N−B), K=1/B−G/3 and |K|≥1/(c_2 ε)−1/(3c). This is conditioning under explicit priors, not a way to infer those priors from noisy data. The checker illustrates a fixed pair, not the arbitrary-factor asymptotic:
`python3 check.py | cmp - replay.txt`. All norms are in normalized compliance units.
