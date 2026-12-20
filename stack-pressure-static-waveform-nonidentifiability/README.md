# Constant-pressure cycling does not identify the sign of a phase-scheduled pressure benefit

Author-side checked mathematics and exact illustrative arithmetic, not an experiment, independent review, or priority claim. Motivation: Wang et al. [Nature Energy 2026, DOI 10.1038/s41560-026-02087-6](https://doi.org/10.1038/s41560-026-02087-6) report a pressure optimum near 12.5 bar in their tested stack/system, strong pressure dependence of degradation pathways, and smaller pressure fluctuations in their compliant bellows fixture than in two previously characterized setups. The paper studies controlled stack pressure; the transfer from that experiment to deliberately charge-phase-scheduled pressure is our question, not a claim made by those authors. No new pressures are prescribed for cells or hardware here. The public archive's catalogue was inspected, but its ZIP was not downloaded through the available tools; none of its raw trajectories enter this proof.

## Exact two-mechanism ambiguity

Take normalized phase t over one cycle, normalized pressure perturbation P(t) around a constant optimum P=0, and a mechanistic model with one pressure-relieved loss f(P)>0, strictly decreasing and convex, and another pressure-exacerbated loss g(P)>0, strictly increasing and convex. Let a,b be positive constants with af'(0)+bg'(0)=0. Choose a nonconstant bounded mean-zero phase shape φ, ||φ||∞≤1, and 0<η<1. Define two admissible aging response models

    D_±[P] = ∫ [a(1±ηφ(t)) f(P(t)) + b(1∓ηφ(t)) g(P(t))] dt.

Each latent pathway in both models is positive with the same convexity and pressure-monotonicity; their **separate entire constant-pressure curves** are exactly af(P) and bg(P). Static lifetime inference based on either pathway's integrated damage cannot distinguish the models. Yet the same mean-zero intervention P(t)=δφ(t) has derivative at δ=0 equal to

    ±η[af'(0)−bg'(0)] ∫ φ² dt,

which is nonzero and opposite. For sufficiently small δ of either sign, one model improves relative to the common static optimum and the other worsens. Smooth φ and small δ make the example consistent with any fixed positive slew bound and amplitude bound. This is a counterexample within a deliberately simple additive memoryless class, not a claim of either sign in a real battery.

A rational illustration uses the analytically positive convex branches f=e^(−P), g=e^P, a=b=1, η=1/2 and ideal two-level φ=±1 in equal halves. For δ=ln(5/4), the constant optimum has total damage 2, while the normalized scheduled response is 73/40 or 91/40 in the two models. The sharp two-level illustration itself is not slew regular; use the preceding smooth small-δ construction for bounded slew.

## Measurements that would remove the first-order ambiguity

Under a smooth response functional D around a periodic equilibrium, an independent forward/backward protocol probes its linear functional on a chosen mean-zero shape φ: [D(P₀+δφ)−D(P₀−δφ)]/(2δ). If the third directional derivative is bounded by M₃ along that path, the bias is bounded by M₃δ²/6; two individual absolute damage errors ≤ε add at most ε/δ. This measurement concerns the complete pressure protocol, not inferred static pressure slope; static tests identify only the response on the constant direction. At fixed error an excessively tiny modulation is not automatically better. Smooth internally delayed models need not be memoryless, but the same directional argument applies only if a differentiable response functional and common periodic preparation are justified. Mechanism-specific trajectories, adjustments of phase, and sufficient matched replicates could constrain that functional; the paper's steady optimum by itself cannot.

Run python3 check.py and compare stdout to replay.txt for the exact normalized example and illustrative bias/noise calculation. Neither synthetic branch forecasts the cited cell.
