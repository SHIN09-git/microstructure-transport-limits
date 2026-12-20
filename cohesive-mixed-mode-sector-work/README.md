# Sector-loop work recovers mixed-mode traction without assuming a potential

Author self-check. A uniform two-component fixture with a stable memoryless branch, known scalar frame normalization, and calibrated drive coordinates, as in the [radial-only measurement result](../cohesive-mixed-mode-radial-only/README.md). This is neither a fracture experiment nor a claim that irreversible cyclic delamination has a memoryless law. The closest physical motivation is the reported possibility of nonsymmetric mixed-mode tangent stiffness in [this adhesive-joint experimental study](https://www.sciencedirect.com/science/article/pii/S001379442300173X). This mathematical protocol asks what independent actuator **work** measurements would establish, not what a radial sensor could infer by itself.

Use drive offsets h∈R², local jumps x and measured two-component force F(h), with x=h−F(h) bi-Lipschitz on the stable branch (for example Lip(F)<1). The physical law is T(x(h))=F(h); no potential assumption is imposed. Let R(r,θ)=e_r·F(re_r) be the measured radial component. For each angle θ also observe the signed **total actuator work** L(r,θ) over the oriented sector boundary: outward from the origin along a reference ray θ_0, then along the arc of radius r to θ, then inward along ray θ. The driver measures work, not merely the scalar force projection on the radial segments. Under the memoryless model,

    W_arc(r,θ)=L(r,θ)−∫_0^r R(s,θ_0) ds + ∫_0^r R(s,θ) ds
              =r ∫_(θ_0)^θ F_tan(r,φ) dφ.

Thus calibrated radial traces and the *sector* (not just full-circle) work together determine the full vector force exactly, by one angular derivative on r≥r_min>0. Once F(h) is known, the law follows from its jump graph. Circular net work alone is insufficient even if known for every radius.

## Sharp directional-budget and bounded-error rate

Assume uniform C^s force fields on the tested annular sector, with s=1 or s=m+α>1, 0<α<1. Use N directions (each provides a full ideal radial trace and its sector-work trace, with the reference ray included), deterministic sup-norm errors ε in both kinds of observation, and a compact accessible jump interval/sector away from r=0 for evaluation. Then the sharp worst-case sup-norm rate is

    max{N^(−s), ε^(s/(s+1))}.

The upper bound interpolates R directly. Arc work at each measured direction has error O(ε) because both radial integrals have length ≤R_max. Angular polynomial difference stencils at grid spacing δ comparable to max(1/N, ε^(1/(s+1))) have derivative bias O(δ^s) since an angular primitive of F_tan is C^(s+1), and noise amplification O(ε/δ). Division by r is bounded on the target. The law comparison at the same jump then uses the uniform bi-Lipschitz fixture map and Lipschitz traction, as in the radial-projector work. This is an ideal continuum-sweep protocol per direction, not a count of scalar samples or an apparatus accuracy.

For the lower bound choose F(h)=η n^(−s)χ(r) sin(nθ) e_θ on an annulus, smoothly cut off away from the origin/boundaries, with η small; compare with F=0. The orbital force is tangent, so every radial read is zero and every full-circle work is exactly zero. Sector work is O(n^(−s−1)) while force/law discrepancy is order n^(−s). The small Jacobian ensures x=h−F is a stable bi-Lipschitz change of variables; for the baseline T=0 the force deviation is also exactly the same-jump law deviation wherever it is evaluated. Taking n proportional to ε^(−1/(s+1)) proves the noise term via common midpoint readings.

For exact data at finitely many adaptive directions, use F_tan=η δ^s χ(r) ψ′((θ−θ_*)/δ) with a smooth compactly supported angular bump ψ in a missed sector of width δ≈1/N, and F_rad=0. The primitive is compactly supported too, so all queried work and radial outputs agree exactly with baseline, **even when a measured sector spans the entire unknown support** (the enclosed angular contribution integrates to zero). The angular support can be chosen away from θ_0. Randomized adaptivity likewise cannot beat order N^(−s) by the disjoint hidden-support prior from the preceding radial-only proof: more than 4N equal disjoint candidate sectors imply that all but at most N supports have the baseline transcript for a fixed random seed, and well-separated candidate laws cannot share one accurate estimate. This does not rely on digital quantization.

## What loop work establishes even before the frame is independently calibrated

In series with an unknown conservative frame, h=x+B(t), B=∇W(t), its additive actuator work is t·dB=d[t·B−W(t)]. For a closed force/displacement loop of a memoryless stable branch this integrates to zero (likewise for known conservative frame adjustments). Therefore a nonzero actuator cycle work in this model cannot be attributed to an unknown **conservative** frame alone. Calibrated conversion back to the local jump law still needs frame information; the [functional frame gauge](../cohesive-nonlinear-frame-calibration-rate/README.md) is not removed by observing loop work. Actual dissipative frame components, friction, path memory, and inconsistent state or sensor calibration are alternative explanations outside the model; this is not a diagnostic to distinguish them.

Run `python3 check.py | cmp - replay.txt` for a rational exact sector-work identity of a polynomial rotational field. The quantitative statistical claims concern bounded deterministic errors and the stated scalar observables, not a fabricated experimental trial.
