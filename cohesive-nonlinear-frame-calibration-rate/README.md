# Nonlinear fixture calibration limits for cohesive inverse tests

Author self-check. A uniform conservative cohesive branch in series with an unknown conservative mechanical frame. Motivation: [Kholkhujaev et al., nonlinear frame calibration](https://doi.org/10.1016/j.precisioneng.2023.02.005) and [Van Vliet, Prchlik and Smith, direct frame measurement](https://doi.org/10.1557/jmr.2004.0036). This is the nonlinear extension of the [matrix compliance gauge](../cohesive-frame-compliance-gauge/README.md), not an exact model of those experiments, a fit to their data, or a transient/crack growth analysis.

## Exact functional gauge, even with known additive reconfigurations

Write t=T(x)=∇Φ(x), frame displacement B(t)=∇W(t), and the jth measured actuator displacement h=x+B(t)+∇U_j(t), with unknown strongly convex complementary frame energy W and known additive complementary energies U_j. On the tested stable branch, exact h/t data are available; t labels the selected branch, not an unknown correspondence across non-injective load histories. Let Ψ be any small smooth complementary perturbation. Set

    x̃=x−∇Ψ(t),   W̃=W+Ψ,
    Φ̃(x̃)=Φ(x)−t·∇Ψ(t)+Ψ(t),   T̃(x̃)=T(x).

Small Lipschitz norm of ∇Ψ∘T ensures the change of coordinates is bi-Lipschitz, and small Hessian of Ψ preserves strong frame convexity. The differential dΦ̃=t·d x̃, so the new law remains conservative. The entire observed h/t graph is identical for **every** additive reconfiguration, nonlinear or linear. At matched stationary states the total energy Φ(x)+(W+U_j)^*(h−x) is also identical, because the Legendre frame term t·(h−x)−W(t)−U_j(t) gains exactly what Φ loses. We use stable single-valued branches below rather than try to model metastable state selection.

Any finite set of external calibrations of W, B, or their derivatives at selected loads is insufficient in an unrestricted smooth class: choose Ψ with compact support in a small open load neighborhood missing those loads. The calibrated quantities, endpoint behavior outside the support, entire actuator responses and total work for load endpoints outside the support all remain exact. This is functional nonuniqueness, not an unknown constant fitted by changing reference specimens.

## Sharp calibration-rate separation

Let the common calibrated loads fill a fixed d-dimensional cube in traction coordinates. Assume B belongs to a uniform C^s class there (s=1 or s=m+α>1, 0<α<1), compatible stable branch, and the full actuator curves are otherwise exact. Compare traction on a common accessible jump subdomain. Under deterministic bounded read noise ε, the two optimal sup-norm identification orders are

    N absolute vector frame-displacement readouts B(t):  max{N^(−s/d), ε};
    N absolute complementary-work readouts W(t):       max{N^(−s/d), ε^(s/(s+1))}.

Each vector read counts once in the first protocol. The second presumes that a scalar W(t) is independently calibrated, not inferred from the same unknown actuator trace. The upper rates use regular grids of loads. Interpolating vector B by stable local fixed-degree polynomial stencils gives the first bound. In the work protocol, estimate ∇W from local differences/polynomial derivatives on a stride comparable to max(N^(−1/d), ε^(1/(s+1))). Derivative bias is O(stride^s) and scalar-error amplification O(ε/stride). For both, x(t)=h(t)−B(t)−∇U_j(t) translates the error in B to local opening error; the uniform Lipschitz slope of the law then bounds the error at a *common jump*. Near-boundary domains use one-sided stencils or restrict to a compact tested interior. No absolute correction to a real machine is inferred here.

For the lower bounds choose an interior linear baseline T(x)=k x and W(t)=c|t|²/2 with positive small constants meeting the stable branch assumptions. Use a smooth compactly supported Ψ(t)=η l^(s+1) ψ((t−t_0)/l). It changes the local traction law at the same jump by k∇Ψ(t), exactly, and retains strong positivity and all fixed outside calibrations when η is small. A load cube of side of order N^(−1/d) missed by the queries gives the N^(−s/d) ambiguity. Indeed run a deterministic adaptive policy on the baseline, select an empty cube among at least 4N+4 equal-volume disjoint possibilities, and use that compact perturbation. The unchanged samples and full actuator graph give identical transcripts. For randomized adaptive policies, pick the hidden support uniformly before running the policy; for each seed at most N supports are touched on the baseline, and one output can be close to at most one unvisited alternative at error below a small constant times N^(−s/d). Pairwise separation follows at a point strictly inside a differing support, using the other law's unperturbed graph there and sufficiently small η so that the compared jump still maps to a load in that neighborhood. Thus the failure probability stays bounded away from zero.

For displacement-read noise, take Ψ of fixed support and gradient amplitude c_0 ε; a midpoint data vector is compatible with both laws and their actuator graphs stay equal. For work-read noise, let l≈ε^(1/(s+1)) and ||Ψ||∞≤c_0 ε; the law difference has order ε^(s/(s+1)). This supplies matching lower exponents even with the corresponding entire noisy calibration field. Additional known *multiplicative* frame reconfiguration may restore B if the same traction labels the same local jump on both measured branches, as in the matrix note; additive adjustments cannot.

Run `python3 check.py | cmp - replay.txt` for exact nonlinear gauge and energy identities in a rational scalar case. The analytic rate proof is not an instrument audit or a sample-size recommendation.
