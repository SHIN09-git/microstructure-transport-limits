# Fekete contrast probes balance model continuation and measurement noise

Author-checked research note; not peer reviewed. In the isotropic two-phase scalar model, the [sharp logarithmic noise exponent](../isotropic-viscoelastic-harmonic-measure-noise-exponent/README.md) concerns ideal access across a bounded contrast band. This note gives explicit finite chosen nodes and an estimator approaching that exponent. Unlike the [noiseless optimum](../isotropic-viscoelastic-optimal-exact-query-rate/README.md), the design does not cluster all queries at the endpoint.

Use the same disk coordinate w, accessible interval K=[0,k], target w*>k, and normalized analytic F(w)=M(x(w))/(1+w)². Fix radius r with w*<r<1. For a∈K define the radius-r Blaschke factor b_a(w)=r(w−a)/(r²−aw), and Green kernel g_r(w,a)=−log|b_a(w)|. Let μ_r be the Green equilibrium probability of K in that disk, with equilibrium constant V_r and potential U_r(w). Choose N **Green Fekete nodes** a_i∈K by maximizing ∏_{i<j}|b_{a_i}(a_j)|. For data F(a_i)+errors of magnitude ≤η, use B_N=∏ b_{a_i} and the rational interpolant evaluated at the target,

    Fhat(w*) = Σ_i F_observed(a_i) B_N(w*)/
                    [B_N′(a_i)(w*−a_i)].

Its worst error is at most

    C_r exp[−N(U_r(w*)+o(1))] (1+η N exp(N V_r)).

The support of K uses real positive contrasts only, and values at a_i are just normalized experimental inputs under the stated idealization.

### Derivative conditioning at Fekete nodes

By the defining optimization, for each i the product over the other N−1 nodes at a_i is maximal over K. Its log-average against μ_r is −(N−1)V_r, so its maximum is at least exp[−(N−1)V_r]. Since |b'_a(a)|=r/(r²−a²), this gives |B_N′(a_i)|≥(1/r)exp[−(N−1)V_r]. In particular nodes are distinct. The terminal prediction amplifies each additive data error only via these explicitly controlled derivatives and fixed w*−k>0.

The empirical Fekete distributions converge to μ_r: the off-diagonal mean Green energy is ≤V_r by independent sampling from μ_r. For a converging empirical subsequence, truncate the Green kernel at M; the diagonal contributes at most M/N and the lower semicontinuity argument bounds the limiting full energy by V_r after M→∞. Equilibrium uniqueness identifies the limit. Since the target does not touch K, its Green kernel is continuous there, so |B_N(w*)|=exp[−N(U_r(w*)+o(1))]. These are standard minimum-Blaschke ideas; see [Fisher and Saff](https://www.math.vanderbilt.edu/saffeb/texts/169.pdf).

### Interpolation and balancing

Apply Cauchy's formula with residues to F(w)/[B_N(w)(w−w*)] on |w|=r. The residues give the displayed rational interpolant, and the contour remainder after multiplying by B_N(w*) is ≤C_r|B_N(w*)| since |B_N|=1 there, w*<r and F is bounded by (1−r)^{-2}. The nodal error contribution is bounded by Cη N|B_N(w*)| e^{(N−1)V_r} from the derivative bound. Taking N approximately log(1/η)/V_r balances these up to polynomial factors, and the finite design achieves exponent U_r(w*)/V_r. Taking r close to one approaches the sharp limiting slit harmonic measure exponent. This does not assert an optimal sample-count constant, and error constants worsen as r approaches the unit circle.

Example in the unit disk: with three nodes and k=3/5, the outer nodes are 0 and k (moving an extreme outward increases every pair separation involving it). The middle maximizes a(k−a)/(1−ka), giving a=1/3. More generally the optimal spacing depends on the disk coordinate and the measurement band, not on equally spaced physical frequency.

Replay: python3 check.py | cmp - replay.txt (checks this three-node stationarity and a finite exact interpolation identity).
