# Two nearly coincident composition centers attain the joint noise-and-reading limit

Author-checked theory draft; no experiment or independent review.

The [fixed-center analysis](https://github.com/SHIN09-git/microstructure-transport-limits/tree/ca3e14479fdb2c8d13feabf98997808f681ed3b8/electrolyte-three-composition-inverse) showed exact aliases for one or two fixed composition centers and rate ε^(1/3) from three suitably fixed centers. If the separation may depend on certified error and budget, *two closer centers do better*: they turn two symmetric interval integrals into a controlled small non-symmetric interval integral. There is no contradiction with exact fixed-design nonuniqueness.

## Statement

Keep the calibrated symmetric primitive readout from the linked model, for one Lipschitz coefficient g (or both ρ and W read simultaneously by ideal pre/post interrupt):
```
J_m(u)=G(m+u)−G(m−u),    G'=g,   0≤u≤R.
```
Assume each scalar read has independent choices of errors bounded by ε in the deterministic worst-case sense (no probabilistic averaging assumption), at any requested center and amplitude that fit a fixed physically positive concentration interval. Suppose the target is uniform accuracy on a fixed closed interval I strictly inside one center's accessible radius. The Lipschitz constant is bounded, with a nontrivial positive amplitude margin so small perturbations are admissible. With at most N calibrated primitive readings per coefficient, the minimax error on I has exact order
```
max{sqrt(ε), 1/N}
```
for small ε and large N. The upper bound needs only two specified means, nonadaptive amplitudes, and simple interpolation. The lower holds even with arbitrarily many possible means, adaptive amplitude choices, and a recorder who also knows the concentration profile and the other coefficient independent of g. This is an information law for the ideal cell, not equipment burden or replication time. All constants allow conversion of the corrected voltage units and interval width.

## Construction

Shift the first mean to 0, and choose the second at h/2. For any target x with the two amplitudes valid,
```
G(x+h)−G(x)
 = sgn(x+h/2) J_(h/2)(|x+h/2|)
   − sgn(x) J_0(|x|).
```
The first difference connects −x to x+h and the second connects −x to x; the formula includes x=0 or −h/2 by assigning the zero-amplitude read value 0. A two-read divided difference estimates g(x) with absolute error at most Lip(g) h/2+2ε/h. Because I sits strictly inside the accessible range, all requested intervals fit for small h. Choose h comparable to max(sqrt ε,1/N) with fixed scaling constants. Place floor(N/2) grid points on I, evaluate the formula at each, and use nearest-point interpolation (adds O(1/N) by Lipschitz continuity). Bounds are uniform for any deterministic signed errors, even shared across reads. At ε=0 the unknown exact two-center periodic alias can still have size O(h), which vanishes only as the design separation is sent to zero; each specific finite h remains noninjective.

## Lower bounds for any protocol

For the noise floor, choose an interior small support of width h and a C∞ primitive bump G₁−G₀=h² d ψ((x−x₀)/h), with d>0 fixed small to stay in the admissible class. Its derivative separation is of order h; the difference of any two primitive values is ≤C h² globally. With h proportional to sqrt ε sufficiently small, *every* possible observation can share a common noisy midpoint record. Under that same record even an adaptive protocol cannot distinguish. If converted to the physical setting, perturb only g while concentration PDE and the other parameter are fixed.

For the reading floor, first run any deterministic adaptive N-read protocol on a fixed constant baseline and record its at most 2N requested interval endpoints. A fixed subinterval of the target then contains an endpoint-free interval of length ≥c/N, by the pigeonhole principle. Put the same smooth bump there with width h comparable to 1/N; it vanishes at all queried endpoints, making the noiseless transcript and all adaptive choices identical. Its derivative has size at least c'/N. The two lower bounds apply simultaneously by taking the larger. The same order lower bound holds for randomized protocols with a fixed maximum N and worst-input expected uniform loss. Choose 8N disjoint admissible intervals, put a width-comparable bump in one uniformly selected interval with an independent fair sign, and keep the other coefficient fixed. For each fixed random seed, along the constant-baseline transcript at most 2N interval supports contain any endpoint. With probability at least 3/4 neither sign of the selected bump changes that transcript, so one common output incurs conditional expected uniform loss at least the bump's derivative amplitude. Averaging over the seed yields the lower bound. No conclusion here uses stochastic error averaging or a merely expected reading budget.

**Endpoint calibration.** With known upper bound η on each endpoint-coordinate error, bounded coefficients make the additional primitive difference error O(η), so one can choose h of order max(sqrt(ε+η),1/N). This is only a deterministic upper bound for errors in calibrated coordinates. It is not a statement about random electrode drift, unequal pre/post states, or separate identification of a transference factor.

**Known nonconstant steady coordinate.** With the independently justified positive transport coordinate ξ=∫D/q from the preceding model, apply this to the two transformed functions in ξ. Two centers now refer to steady endpoint groups in ξ; preparation means typically vary with amplitude. Unknown coordinate errors need independent calibration. Negative statements for a single fixed mean with asymmetric dynamics are not proved.

Run `python3 check.py | cmp - replay.txt` for exact signed-interval identities including negative x and the zero coincident endpoint. The optimization and adversarial certificates above are mathematical, not empirical. No priority or journal-ranking claim.
