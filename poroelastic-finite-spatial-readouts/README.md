# Finite spatial readouts for homogeneous Biot parameter recovery

Author self-check. Uses the [normal-operator reduction](../poroelastic-mixed-drainage-exact-alias/README.md), with quasistatic elastic frame and a **uniformly drained surface**, on a positive real Laplace parameter s. The readouts are ideal calibrated real transfer coefficients of prescribed horizontal modes, not single uncalibrated punch forces, Fourier modes truncated by a finite specimen, or an experimental demonstration. The [classical gel indentation analysis](https://doi.org/10.1063/1.3370354) has an incompressible undrained response; in the present constitutive notation this corresponds to c=0. Our positive-storage ambiguity does not contradict that experiment’s three-parameter reduced model. [Lin’s poroviscoelastic flat-punch paper](https://doi.org/10.1016/j.ijsolstr.2019.11.020) treats the forward problem with different drainages. This stage gives a finite inverse theorem for a different, explicit Fourier-readout protocol.

## Three normal modes determine exactly the three observable invariants

In the notation of the preceding proof, write B=Z_u−Z_d>0 and u=k^(−2)>0. The observable normalized normal impedance is

    Z(u)=Z_u−B F(Cu),       F(x)=2/(1+√(1+x)).

For three ordered u_1<u_2<u_3, take the ratio R=(Z(u_2)−Z(u_1))/(Z(u_3)−Z(u_2)). Write D(x)=−F′(x)=1/[v(1+v)^2], where v=√(1+x). Then

    R(C)=∫_[u_1,u_2] D(Cu)du / ∫_[u_2,u_3] D(Cu)du,
    x D′(x)/D(x)=−3/2+1/v+1/(2v²).

The second expression strictly decreases in x>0. Differentiate log R with respect to log C: the difference of the two weighted averages of that expression is strictly positive, since the u intervals are separately ordered and have disjoint interiors. Therefore compatible three-mode data uniquely identify C>0. The limiting ratios are the interval length ratio as C→0 and the ratio of the integrals of u^(−3/2) as C→∞. Once C is found, two linear equations determine B and Z_u, hence Z_d. A simple implementation can bracket/bisect C using monotonicity. For only two modes, each C in an open neighborhood of a nondegenerate truth gives compatible positive invariants by solving two linear equations, and these invariants still satisfy the strict physical inequalities. Thus two modes are not generally sufficient *within this normal-only fixed-s protocol*; this is not a lower bound for all mechanical experiments.

Local stability is quantitative on any compact admissible interior parameter interval (B bounded away from zero, C∈[C_min,C_max], 0<C_min≤C_max<∞ and fixed distinct modes): the ratio and linear solve have nonzero denominators, R′ is continuous and positive, and the inverse is locally Lipschitz with an interval-dependent constant. No uniform conditioning over arbitrary diffusivities: at fixed Z_d,Z_u, each Z(Cu) tends to the same Z_d as C→0 and to the same Z_u as C→∞, with deviations O(C) and O(C^(−1/2)) respectively at fixed modes. In either regime C and 2C can produce arbitrarily small absolute observation differences despite a factor two in κ for fixed remaining moduli/storage. This shows why selecting modes around the diffusion crossover matters; no specimen/measurement cost claims.

## Full parameter recovery and the positive-storage gauge

If α>0 is known, every physically admissible G in the open interval Z_u/2<G<2 Z_d is consistent with the same normal invariants:

    M=G/(1−Z_d/(2G)), β=(1−Z_u/(2G))/(1−Z_d/(2G)),
    S=α²/[M(1−β)],   K=M−4G/3, c=β S, κ=s S/C.

Conversely these formulas are forced. The upper constraint is K>0; the lower is c>0. A single calibrated in-plane displacement ratio at one of the modes gives G from v/w=1−Z/(2G) and removes this gauge. If α itself is unknown, simultaneous rescaling (α,c,κ) to (aα,a²c,a²κ) leaves all mechanical displacements unchanged for no hydraulic input. One extra outward fluid flux readout suffices at one drained mode: with m=√(k²+C) and w≠0 at the surface,

    j_out/w = κ p′/w = 2α G s k / [M(m+k)].

Indeed the fully drained pressure is p=(−α h(0)/(MS))[exp(−kz)−exp(−mz)] and h(0)=−2Gkw. After the lateral readout, M/G is known, so flux calibration fixes α and then c,κ. These observation claims require known absolute calibrations and a common matched spatial mode; no minimality is claimed for the flux protocol beyond the stated rescaling obstruction when only mechanical data are used.

An independent known storage c also removes the G alias when α is known, without a transverse observation. Put T=2G−Z_d>0, A=c/(2α²). Algebra yields B=T²/[T+A(T+Z_d)^2]. Its derivative is strictly positive: with D=T+A(T+Z_d)^2, the derivative numerator is T[T+2A Z_d(T+Z_d)]>0. Thus known c, including c=0, recovers G by a scalar monotone inversion. At c=0, G=Z_u/2 exactly; this is why the common incompressible-undrained reduction does not suffer the positive-unknown-storage gauge.

Run `python3 check.py | cmp - replay.txt`. The exact rational synthetic example has C=s=1 and u=(3,8,15); normalized pressures and displacements are mathematical benchmarks, not instrument tolerances.
