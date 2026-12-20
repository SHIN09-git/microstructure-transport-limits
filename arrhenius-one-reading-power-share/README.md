# Inferring an Arrhenius phase's power share from one conductivity reading

Author-checked theory, not independently reviewed or measured. Same fixed scalar two-phase periodic medium, fixed loading direction and activation convention as the [multiple-switch note](https://github.com/SHIN09-git/microstructure-transport-limits/blob/01844b2291d3281348e1205ff3813fc0b074b884/arrhenius-power-dominance-switches/README.md). The data here are true volume fraction, intrinsic phase contrast x>0, and a directional homogenized conductivity K normalized by the phase-1 conductivity. No geometric or isotropy prior is used. The Bergman/Golden–Papanicolaou spectral idea and the Wiener value bounds are classical; see [Golden and Papanicolaou (1983)](https://www2.math.utah.edu/~golden/docs/publications/Golden_Papanicolaou_CMP_1983.pdf). The derived quantity is the local phase-power share and its sharp range conditioned on a conductivity value, not a new claim about the classical spectral representation.

## Formula

Let 0<f<1 be phase-2 fraction, x≠1, and define

    a=min(1,x), b=max(1,x), L=x+(1−x)f, m=x/K.
    R_min = 1/b + (b−m)²/[b m (b−L)].
    R_max = 1/a − (m−a)²/[a m (L−a)].

The compatible range of the phase-2 power share w=x k'(x)/k(x), in sharp closure over two-phase geometries, has endpoints

    (x R_min−1)/(x−1) and (x R_max−1)/(x−1),

ordered increasingly (the order reverses when x<1). For x=1 the share is exactly f without any reading. An infeasible K outside [x/L, 1−f+fx] does not have compatible scalar two-phase models with the stated f and x. If a measurement has a known interval, intersect it with that feasible interval and evaluate endpoint formulas: both w bounds increase with K when x>1 and decrease when x<1. At x=30 and f=1/20, a normalized value K=12/5 forces w≥490/841≈.58264; K=3/2 instead forces w≤.32224, while K=2 leaves dominance undecided. No temperature differentiation is necessary for these ideal statements.

## Dual spectral coordinate and moment problem

Let Y be the L² periodic divergence-free fields, including constants, and P_Y its orthogonal projection. Write χ for the phase-2 indicator, T=P_Yχ restricted to Y, a_x=1+(x−1)χ. The flux j_x solves P_Y a_x^(-1) j_x=e, which follows from the periodic cell equation and a_x^(-1)j_x=e+∇φ. On Y this operator is I+(x^(-1)−1)T. The probability spectral measure μ of T at unit e lies on [0,1] (T is a positive contraction). Its first moment is f, so

    k(x)=∫ x/[x+(1−x)t] μ(dt),     ∫t μ(dt)=f.

This also follows directly from the spectral theorem for the compressed multiplication operator, rather than a hypothesis about the geometry. Each kernel is the harmonic conductivity of a one-dimensional laminate of phase-2 fraction t.

Push μ forward by l=x+(1−x)t. It becomes a probability law on [a,b] with mean L and E(1/l)=K/x. Tilt it by (1/l)/(K/x) to probability ν. The two known moments become Eν(l)=m, Eν(l²)=Lm. Conversely any such ν gives μ(dl)=(l/m)ν(dl), preserving normalization, mean L and K. The desired share equals (x R−1)/(x−1), R=Eν(1/l), by differentiating the kernel.

For the upper R use ν supported on {a,c_a}, c_a=m(L−a)/(m−a). For the lower R use {c_b,b}, c_b=m(b−L)/(b−m). These are the unique candidate two-point measures with the stipulated moments, with coalescence interpreted by continuity. Feasibility follows from mean and variance bounds: for example c_a=m+Var(l)/(m−a), so m≤c_a≤b. Quadratic interpolation of 1/l through a and c_a (double at c_a) lies above 1/l on [a,b]: the remainder has the sign of f'''(ξ)(l−a)(l−c_a)², which is nonpositive. Interpolation through b and c_b (double) lies below for the same reason with l−b≤0. Expectations of these polynomials depend only on the two measured moments; the proposed laws attain equality. Using Eν(1/l)=(a+c_a−m)/(a c_a) for the upper two-point measure and its corresponding lower expression gives precisely the displayed formulas. The degenerate endpoint moment laws reduce to ordinary arithmetic and harmonic laminates. Both R expressions decrease with m (differentiate the squares divided by m), proving the stated reading-interval rule.

## Sharpness in the actual geometry class

Each probability μ with finitely many atoms is a convex combination of one-dimensional harmonic responses, realized as the limit of the parent's finite stripe construction. Both limiting endpoints use at most two atoms. All intermediate shares arise in the spectral relaxation by convex interpolation of ν at fixed K, then inversion of the tilt (or, equivalently, by mixing μ with the same K).

For interior readings, sharp closure can be taken even among geometries with *exactly* the stated K and f, not only K approached in a limit. Indeed the two extremal spectral laws depend continuously on K in a small interval about the interior target; likewise do convex interpolations at fixed mixture weight. At contrast x realize this family by the same construction with finite N fine periods. All phase fractions are exactly f. The conductivity of these finite geometries is continuous in the stripe parameters: coefficients converge in measure with uniform positive bounds, and any fixed optimal primal and complementary flux trials prove the upper and lower semicontinuity. At large N, the endpoint geometries for two nearby target readings straddle K strictly by the parent's uniform cutoff estimates. The intermediate value theorem supplies an exact K. Let the nearby readings shrink to K while increasing N; the curvature-free secant estimate from uniform local convergence of concave k_N gives convergence of derivatives to the requested endpoint or interior share. At endpoints of the feasible K interval use pure arithmetic/series laminates directly. These are direction-wise results; no simultaneous tensor or transverse connectivity assertion follows.

## A no-switch band without a conductivity reading

Optimizing over K in its feasible interval gives just the two endpoints from serial and parallel mixtures, w_series=f/[x(1−f)+f] and w_parallel=fx/(1−f+fx). They are sharp as fixed geometry-independent bounds, with their order decided by x. For f<1/2 the phase-2 share cannot reach 1/2 anywhere strictly between f/(1−f) and (1−f)/f, regardless of morphology. The conclusion reverses with the phase labels if f>1/2. A small fraction may dominate for *very low* contrast through high dissipation in series, which is distinct from carrying an abundance of flow trajectories.

Run python3 check.py and compare replay.txt. Exact fractions verify the sample bounds and the equality conditions of two constructed spectral endpoint laws. No instrument calibration or ability to realize these layered limits in a given material is inferred.
