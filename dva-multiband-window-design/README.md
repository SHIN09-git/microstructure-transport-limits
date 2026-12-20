# Separated short voltage windows can replace a second sensor in local resolution exponent

Author self-check, not independent review, experiment or priority claim. Extend the [local minimax theorem](../dva-window-minimax-expansion/README.md). Compare using one voltage channel at separated short charging-state windows to adding a thickness channel within one window. Allow an independent unknown affine voltage baseline in each window, without assuming cross-window offset calibration. No claim that traversing intervening charge is free.

The same four-parameter equilibrium reference model V(q,θ)=f(x₀+a q)+g(y₀+b q) has a>0,b<0 and calibrated smooth references. Fix window centers at q_j with positive separation and take all half-widths w→0. Each window has separate arbitrary affine baseline and deterministic pointwise noise ≤ε. On a fixed small admissible ball, the following local worst-case rates match if the indicated four-row joint Jacobian is nonsingular:

1. At one center, orders 2–5: Θ(min(1,ε/w⁵)).
2. Two centers, orders 2,3 at each: Θ(min(1,ε/w³)), the same exponent as joint voltage/dilation at one center under its own rank condition.
3. Four centers, order 2 at each: Θ(min(1,ε/w²)).

The 1 denotes a fixed prior scale, not a measurement unit. Centers converging together as w shrinks are not covered. The 4-center rate is also the best possible exponent under per-window arbitrary affine baselines: match independent value and slope in every window for any two nearby parameters, leaving O(d w²), where d is parameter separation.

## Proof

Within a window use r+1 positions at fixed relative coordinates (r=5,3,2), interpolate the degree-r polynomial, keep the indicated coefficients of order m≥2 and rescale by m!/w^m. Affine terms cancel precisely. For exact model readings the joint transformed map is the joint jet map plus O(w) in C¹, by Taylor expansion in q uniformly with a parameter derivative. Its Jacobian stays close to the invertible center matrix on a sufficiently small fixed convex ball. Integrating differences along straight line segments proves a uniform lower-Lipschitz bound. Exact fitting of transformed observations incurs O(ε/w^r); Taylor expansion is only a conditioning argument, not a truncation of the forward fit.

For the lower bound, hold all informative jets of order <r fixed at all selected centers. They are an independent subset of full Jacobian rows (empty subset when r=2), so the implicit function theorem supplies a nontrivial local level curve. Move distance d and independently choose the affine terms to align value and slope at each center. Observable differences are ≤C d w^r by the vanishing raw Taylor jets through r−1 and the O(d) bound on derivative differences. Taking d proportional to min(1,ε/w^r) makes the same data admissible for two different parameters, even with continuum observations. Rate comparison is in per-window width (same exponents in total observed length for a fixed number of windows); travel and sample cost are excluded.

## A common nondegenerate reference

Take x₀=y₀=1/2,a=1,b=−1; f(z)=z³/6, g(z)=−z⁵/20 where z is stoichiometry minus 1/2. Linear slopes may be added without changing the result. The second-jet Jacobian row at t is (1,3t,−3t²,−5t³). Differentiate it with respect to t for higher jet rows. One center gives the confluent Taylor rows; two centers with their first derivatives give a Hermite–Vandermonde matrix; four distinct centers give an ordinary Vandermonde matrix. Each is nonsingular. This is a synthetic reference; check the actual calibrated Jacobian before choosing centers. Run python3 check.py and compare stdout with replay.txt.
