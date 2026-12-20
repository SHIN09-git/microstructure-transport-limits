# Many robust Arrhenius switches in isotropic 3D require a growing contrast range

Author-checked continuum follow-up to the [compact-band 3D isotropic count bound](https://github.com/SHIN09-git/microstructure-transport-limits/blob/cc624cbd01c16d678f659e056129fc924d053548/arrhenius-3d-isotropic-zero-count/README.md), not independently reviewed or measured. This proves a different positive construction: at exact half volume and exact cubic symmetry, a fixed nonzero sign margin is possible for arbitrarily many switches if the permitted contrast range grows. Neutral coated spheres and isotropization by oriented sequential laminates are established tools; see [Milton, The Theory of Composites, Chapters 3 and 7](https://doi.org/10.1137/1.9781611977486.ch7). The increment is the switch sequence and matching order of the contrast budget, not the coated-sphere formula.

Fix margin γ=1/80 for h=2xk'/k−1. The maximal number of alternating robust switches in [1,B], among cubic periodic three-dimensional two-phase continua with exactly equal volumes, grows as Θ(log B) as B→∞. Constants are conservative. The examples use widely separated intrinsic contrasts and geometrical scales, with no claim of practical temperature range, fabrication, or all-direction percolation of either phase.

## General upper bound on robust switches

From the [harmonic mixture representation](https://github.com/SHIN09-git/microstructure-transport-limits/blob/334321f64c387f6c0de7d748a63df29cfcf8d105/arrhenius-one-reading-power-share/README.md), let a_t=x H'_t/H_t=t/[x+(1−x)t], and use mixture weights proportional to H_t at each x. Then w=E_x a_t, and a_t'=−a_t(1−a_t) in the variable log x. Differentiating the weights yields

    d w/d log x = E_x[−a_t(1−a_t)] + Var_x(a_t)
                = −w + 2 E_x(a_t²) − w².

Since w²≤E_x(a_t²)≤w, this is between −w(1−w) and +w(1−w). Consequently |d h/d log x|≤1/2 in every dimension and for every morphology. Opposite signs of magnitude at least γ require log-contrast spacing at least 4γ, so there are at most log B/(4γ) such switches. This bound concerns robust alternation, not arbitrarily tiny extra roots.

## Isotropic building blocks and trace isotropization

Take a coated sphere with phase-2 core fraction p and phase-1 shell. The classical neutral exterior conductivity in dimension three is

    H_p(x)=1+3p(x−1)/[3+(1−p)(x−1)].

It is the limit of actual two-phase periodic cells with exact fraction p: pack a cubic-symmetry collection of finitely many disjoint coated balls, filling arbitrarily close to the whole volume, and fill the leftover region with the two phases at fraction p and cubic symmetry. Such packings follow by taking arbitrarily small balls in a fundamental region of the finite cube rotation group, a Vitali disjoint cover, and finite partial packs, then rotating. A symmetric leftover of any fraction can be chosen via radial sublevel volume. The exact neutral fields in the balls match a common affine potential and constant exterior normal flux, so furnish primal and complementary trials on the replaced filler. For fixed positive x, both energies differ from the uniform exterior-material calculation only by O(leftover volume) on the filler. This proves convergence (uniformly on compact positive x), while symmetry makes each finite effective tensor scalar.

For any finite mixture of such isotropic constituents, layering normal to one axis gives tensor diag(A,A,B_h), where A is the weighted arithmetic conductivity and B_h the corresponding harmonic one. The isotropic response T=(2A+B_h)/3 is attainable in closure with the same exact overall phase fractions. To see it, write a uniaxial tensor as diag(p_*,q_*,q_*). Rotate a copy to interchange the p_* and one q_* axes, then layer equal amounts normal to the common q_* axis. The two remaining entries become (p_*+q_*)/2 by arithmetic averaging, and the common normal entry remains q_*. Up to permutation the new uniaxial pair is (q_*,(p_*+q_*)/2). Trace is unchanged and the difference magnitude halves. Iterate at separated scales, using weights and rotations independent of x. Finally impose exact cubic symmetry by filling the fundamental regions of a cube with full small-cell replicas of the corresponding rotated anisotropic seed. The leftover strips tend to zero width and are filled symmetrically at the same fraction. At each finite scale cubic symmetry makes the true response scalar. Local periodic homogenization on the interior of each fundamental region gives the grouped rotated tensors in the scale-separation limit; their uniform closeness to scalar T squeezes the effective tensor. Thus the isotropic trace approximation is obtained simultaneously on compact contrast bands. Uniform bounds and concavity give derivative convergence at fixed tests by the secant argument used earlier.

## Explicit robust sequence

Write s=3/(1−p)−1. For s≥16,

    H_s(x)= 2/s + (s−1−2/s) x/(x+s),
    G_s(x)=2xH_s'(x)−H_s(x).

For x≥1, |G_s(x)|≤H_s(x)≤min(x,s), since each positive kernel has elasticity in [0,1]. At the two contrast tests s/3 and 3s the nonconstant kernel factor x(s−x)/(x+s)² is respectively 1/8 and −3/8. Therefore G_s(s/3)≥s/16 and G_s(3s)≤−s/8.

Use a base block of weight 3/4, contrast blocks with
    w_j = (1/16)·256^(-(j−1)),  s_j = 16384·65536^(j−1),  j=1,…,m,
and a pure phase-1 block of all remaining weight. Set the base core fraction to p_0=(1/2−Σ w_j p_j)/(3/4), preserving exactly half volume. It lies in [1/2,2/3]; the pure phase-1 weight is ≥1/8. Let A and B_h be the arithmetic and harmonic conductivities of these blocks, and let W_j=w_js_j≥1024. At either test for j the earlier-branch magnitude in G_A is ≤W_j/255, the later-branch magnitude is ≤3W_j/255, and the base and pure block together contribute magnitude ≤8. The latter holds because the base has s≤8 and their weights sum at most one. Likewise A at each test is ≤(1+4/255)W_j+8. The harmonic term satisfies B_h≤8 because the pure phase-1 block persists; its elasticity is a weighted mean of the individual elasticities, so |G_(B_h)|≤8.

Combining gives |2 G_A+G_(B_h)|≥W_j/16 with the sign of the jth contribution at both tests, while 2A+B_h≤3W_j. Thus the trace-isotropic curve has h(T)≥1/48 at x=s_j/3 and ≤−1/48 at x=3s_j. By the above exact-cubic approximation and derivative convergence, finite composites retain signs and margin 1/80 at all these *finite* tests. Ordering the 2m tests gives 2m−1 switches below B=3s_m. Their count is proportional to log B with the fixed geometric scale ratio, as required.

Run python3 check.py and compare replay.txt. The checker certifies the rational branch amplitudes and verifies a four-branch mixture's exact signs as an illustration; the proof of a real continuum approximation is separate.
