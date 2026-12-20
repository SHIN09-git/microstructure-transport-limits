# Exact cohesive-law ambiguity under all uniform displacement drives

Author self-check. A periodic antiplane elastic strip, positive cohesive laws, quasi-static **global energy-minimizing** equilibrium selection at each imposed displacement, and no irreversible internal state. This is not a claim about metastable load paths, local stability, full mode-I crack growth, or experiments. The convex hull mechanism is the classical Maxwell construction. The contribution here is an explicit pair of physically signed cohesive laws with the same fracture energy and identical complete elastic fields for every uniform drive, together with a second-fixture discrimination proof. It complements the [stable off-plane logarithmic result](../cohesive-offplane-sharp-log-stability/README.md), which assumes a small negative slope and one nonuniform drive. For fracture identification precedents see [Hong and Kim](https://www.sciencedirect.com/science/article/pii/S0022509603000231) and [the work-of-fracture near-alias study](https://doi.org/10.1061/%28ASCE%29EM.1943-7889.0000254); our exact equality concerns the much simpler strip model.

## Uniform drives expose only the lower convex envelope

Use G/L=m>0 (strip shear modulus over height), top displacement g constant in x, bottom trace b(x), and cohesive jump D=2b. If Φ′(D)=T(D), set C(b)=m b²/2+(1/2)Φ(2b). Per-period energy, up to constants depending on g only, is

    ∫ [C(b(x))−m g b(x)] dx
      + (1/2) ∑_(n≠0) [L_n−m] |b_n|²,

with consistent normalized Fourier and spatial measures and L_n=G|n|coth(|n|L)>m for n≠0. The lower bound is the scalar minimum of C(b)−mgb and is attained by a constant minimizer. Equality requires all nonzero modes to vanish. This proves that spatial displacement and reaction profiles introduce no extra information when the loading and globally minimizing field are uniform. The scalar *minimum value* is determined by the lower convex envelope, but the minimizer set at a supporting chord can depend on whether C touches the envelope in its interior. Below we check true minimizer sets, not just their minimum values.

## Explicit positive pair, exact on the first fixture

Set m=1. Define a C¹ convex baseline C_* by derivative

    p(b)=b for b≤0;  4b on [0,1];  4 on [1,2];
         3+b/2 on [2,6]; b for b≥6.

Let ζ=(b−1)^2(2−b)^2 on [1,2], zero elsewhere, and C_i=C_*+a_i ζ with a_1=1/8,a_2=1/4. Both effective tractions are T_i(2b)=p(b)−b+a_i ζ′(b). They increase from zero up to identical peak 3 at b=1, are strictly decreasing and positive for 1<b<6, and are zero afterwards. Indeed |ζ′|≤1/2 and −1≤ζ″≤2 on [1,2]. They differ inside that interval (e.g. at b=5/4), yet the integrals over jump D of T_i are exactly equal because the added derivative integrates to zero. Their lower convex envelope is C_*: any convex minorant is bounded by the common chord on [1,2], and C_* already lies below and agrees elsewhere.

For g≠4, the scalar minimum of C_*−gb is at a unique point outside the open chord, where both added terms vanish. At g=4 the true minima for both laws are exactly b=1 and b=2, not the chord interior, because ζ>0 there. Every drive g therefore has the same allowed global equilibrium fields and the same reaction(s), including the tie. By normalization U(y)=b+(g−b)y/L for these fields; even complete spatial snapshots of this equilibrium family cannot resolve the two laws. This says nothing about observations of transients or a displacement-path algorithm following local metastable states between jumps.

## A second known stiffness separates the pair with only normal-to-interface shear transfer

Use the same two laws and choose a second strip geometry with m′=G/L′=2. The scalar energy derivative becomes 2b+T_i(2b); it strictly increases because the most negative derivative of T_i(2b) with respect to b is ≥−5/4 on [1,2], and outside it is ≥−1/2. Thus all global responses are single-valued, and the complete uniform drive reveals each law by inversion b↦g=b+T(2b)/2. More generally this holds when m′ exceeds the largest magnitude of the negative slope in b of the traction function.

At b*=5/4, the first law has T_1(2b*)=355/128; choose g*=675/256. Then b_1=b* and the second law has traction larger by exactly 3/128 at b*. Both actual b values lie in [1,2] (the common endpoint g are 5/2 and 3). On this range 2b+T_2(2b) has slope at most 2 and positive; therefore b*−b_2≥3/256. This is a strict calibrated fixture-based displacement difference and does not need comparing numerically close full-field simulations.

Run `python3 check.py | cmp - replay.txt` for exact endpoint, cohesive energy perturbation and second-drive algebra. The environmental fixture is a mathematical change in height/stiffness, not a verified experimental protocol.
