# Equal exposed area and equal static access capacity do not fix screened patch response

Analytic note, author self-check. This uses the [screened Robin energy for dilute periodic spots](../pitt-dilute-spots-screened-capacity/README.md). [Grebenkov and Maurette](https://doi.org/10.1103/mtgh-d591) develop the static reactive capacitance of flat patches and an approximation using area and electrostatic capacitance. The counterexample below concerns an **exact finite-screening response**, not the accuracy of that static approximation and not a manufactured sample.

## Result

There are two sets of three identical disjoint small circular kinetic spots with exactly the same total exposed area and exactly the same **unscreened perfect-access capacity** (energy reciprocal at χ=0, β=∞), yet different screened reactive capacities for any fixed positive screening χ as their spot-to-separation ratio tends small. The local rates can be identical between the two layouts and finite, with any chosen common local finite Biot number. Alternatively one can tune the construction to match the unscreened **finite-reactivity** capacity instead of perfect-access capacity, for that chosen rate; we do not assert both static quantities match simultaneously.

At the same positive screening and finite reaction, the two inverse capacities differ by an order-one term in the normalization of the *cluster footprint*, on top of the common order-1/ε resistance of three spots of small radius ε. Thus the relative difference vanishes in this dilute cluster limit; it is an exact non-determination and identifies the first position-dependent term, not a promised large effect or a materials measurement.

## Uniform three-spot expansion

Write K_χ(d)=exp(−χd)/(2πd). Let P be three radius-ε disks at centers with all pair distances d_ij in a fixed compact subinterval of (0,∞). Let R denote the minimum mass-one screened energy with Robin L² penalty, as in the parent note. If local Biot number is B=βε on each radius-ε spot (B fixed positive or infinite), let L=R_(χε,B)(unit disk) be its single-disk rescaled resistance. Decompose a nonnegative charge density into component masses p_i. Then uniformly in those masses and shapes of the three **normalized** component densities, the inter-disk sum differs from Σ_(i≠j)K_χ(d_ij)p_i p_j by O(ε): across disks all distances deviate from center distances by at most 2ε, with bounded kernel derivative on the separation range. Self energies plus penalty minimize to (L/ε) Σ p_i², by independent unit disk minimizers or approximations of their infima. This also covers pure access B=∞ when minimizing over L² approximations to positive finite-energy measures; the static constant L has finite positive lower and upper bounds, uniformly for χε in any small interval.

Consequently
```
R = L/(3ε) + (2/9) Σ_(i<j) K_χ(d_ij) + O(ε).
```
For the lower bound use Σp_i²=1/3+||p−(1/3,1/3,1/3)||², and the inter-disk quadratic changes by at most C||p−(1/3,1/3,1/3)||; minimizing (L/ε)t²−Ct costs O(ε). The matching upper bound uses equal masses with independent approximate disk minimizers. The resistance depends continuously on center spacing within separated layouts because only the cross-disk kernel changes, uniformly by at most the maximum change of its entries times the charge squares, regardless of concentration. No differentiability of the capacity optimizer is required.

## Matching static capacity without matching the screened spectrum

Take layout A equilateral with side 1. Layout B is three collinear centers at successive distances d,d (so the third distance is 2d). Static cross-energy sums agree at d0=5/6:
```
Σ_A 1/d_ij = 3 = 2/d0 + 1/(2d0) = Σ_B 1/d_ij .
```
For each small ε, keep A and vary d near d0. The common disk self-resistance cancels in the difference. The leading static difference is a nonzero constant times (5/(2d)−3), with uniform O(ε) residual. Taking d0±Cε gives opposite signs for sufficiently large fixed C. By continuity there is d_ε=d0+O(ε) that **exactly** matches the total unscreened access resistance (or the fixed selected finite-B static resistance). Equal radii ensure equal area.

At screening χ>0, the new collinear-minus-equilateral resistance has limit
```
[ (12/5) exp(−5χ/6) + (3/5) exp(−5χ/3) − 3 exp(−χ) ]/(9π) > 0.
```
The weights 12/5 and 3/5 sum to 3 and their normalized weighted mean distance is exactly 1; strict Jensen inequality for exp(−χ d) proves positivity for each fixed χ>0. For χ=6 log 2, the bracket is exactly 147/5120 and the resistance gap limit is 49/(15360π). The common screened disk term cancels because local κ and the disk radii are identical. The O(ε) readjustment of B used to match the unscreened value does not change this limit. The result uses three different physical patches and not rotations or translations of one arrangement.

In the periodic electrode cell model, after fixing a sufficiently small three-spot cluster pair from this construction, the independent dilute-cell limit transfers the unequal screened local energy terms to unequal model response under the proved finite-frequency scaling. No empirical electrode-area or coating estimate is certified by this argument.

## Replay

`python3 check.py | cmp - replay.txt` verifies the static matching coefficient, weighted mean and strict screened witness using exact fractions. The existence of *exact* d_ε is the continuity proof, not a numeric matched capacitance.
