# Cohesive traction is not identifiable from a force-controlled relaxation curve unless stiffness exposes the hidden branch

Research draft, author checked; not independently reviewed or experimentally validated.

[Cohesive fracture models](https://doi.org/10.1016/0022-5096(94)90003-5) use interface traction–jump relations rather than assuming a single brittle surface energy. The [frozen contact analysis](https://github.com/SHIN09-git/microstructure-transport-limits/tree/b2a7debab28fe61467fda6cdac7d481792e82b5a/fracture-contact-gap-readout) concerned a convex unilateral constraint. Here one scalar cohesive opening may have a smooth nonconvex softened energy. The model is a substantially simplified equilibrium observation, not a fit to that cohesive crack paper, not a dynamic instability criterion and not an irreversible unloading law.

## Exact observation class

For opening v≥0, effective linear stiffness k>0, and force x, let
```
D_k(x) = sup_(v≥0) { x v − k v²/2 − Φ(v) },    Φ(0)=0, Φ≥0 .
```
Think of D_k as the globally minimized reference-relative energy release. Extend Q_k(v)=k v²/2+Φ(v) by +∞ for v<0. Then D_k=Q_k* is the Fenchel conjugate, and the entire force curve determines precisely Q_k** (the lower closed convex envelope). The omitted portion is not numerical noise: two potentials with the same envelope have exactly the same ideal observable, and stable load-displacement states can skip that portion.

**Exact indistinguishable smooth softening laws.** Suppose test stiffnesses have finite upper bound K. Choose a positive increasing saturating baseline Φ(v)=G[1−exp(−a v)], G,a>0 with Ga²>K. There is a fixed compact interval inside v>0 where Φ''<−K. Pick a nonzero smooth nonnegative bump supported strictly inside it, with amplitude so small that adding it preserves positivity, monotone traction softening (Φ'>0, Φ''<0 in the perturbed region), and saturation. For every 0<k≤K and every force x the objective x v−Q_k(v) is strictly convex on the original interval, hence has no maximizing point in its interior. Raising Φ inside therefore leaves the set of global maximizing openings and every force observable D_k exactly unchanged. Local traction laws differ even though all these globally relaxed force-controlled tests agree. This construction compares baseline and raised laws; it does not assume observable metastable branches or dynamics are identical.

## Stiffness exposes the missing branch and gives a stable inverse

If the curvature lower bound Φ''≥−M is known, choose k≥M. Then Q_k is convex, so the entire traction potential is `Φ(v)=D_k*(v)−k v²/2` exactly. With a strict margin k>M, at any target v the required load is x=kv+Φ'(v); a finite load window is sufficient only where those supporting loads and neighboring ones are covered. A direct displacement-controlled traction experiment is, of course, a different way to expose the branch.

For general Φ, the partially determined lower profile L_k(v)=D_k*(v)−k v²/2 is nondecreasing in k. For k₂≥k₁, the convex function Q_(k₁)**+(k₂−k₁)v²/2 stays below Q_(k₂), giving the claim. As k→∞, L_k increases to Φ pointwise for proper lower-semicontinuous nonnegative finite Φ at a target v. Indeed evaluating the second conjugate at x=kv gives
```
L_k(v) ≥ inf_(y≥0){ Φ(y)+k(y−v)²/2 }.
```
As k grows, nearly minimizing y converge to v and lower semicontinuity applies. The opposite inequality L_k≤Φ is automatic. Thus a stiffness sweep has a precise interpretation: bounded tests can leave a common invisible interval, while a sufficient curvature bound or unbounded stiffness removes the obstruction.

If the fully exposed D_k has uniform error δ over the needed supporting loads (in particular, over all x is sufficient), the restricted conjugation used in that load range does not amplify the uniform error. On an interior opening interval with a fixed curvature bound, ordinary difference quotients of the recovered energy then give a traction error O(sqrt δ). This exponent is sharp for the stated uniform-error class: two positive monotone smooth laws differing by a small compact smooth bump of height dδ and width sqrt δ remain in fixed curvature bounds and have traction difference of order sqrt δ; all their load curves differ by at most dδ by the sup representation, at every k. Thus even exact stiffness variation with finite deterministic energy noise cannot remove the derivative penalty without new information. Boundary endpoint derivatives require one-sided neighborhoods as usual.

## Why a softening threshold can also spoil square-root release stability

For convex nonnegative Φ with Φ(0)=0 (including hard unilateral contact as an indicator), the unique optimizer is prox_Φ(x/k); using its optimality at 0 gives D_k≥(k/2)v² and derivative D'_k=v. It follows that sqrt(2 D_k) is 1/sqrt k-Lipschitz in x, by regularizing the square root near zero. In contrast the same smooth saturating Φ above can have a jump-to-open threshold. For example choose parameters with Ga>sqrt(2kG), and define x_c=min_(v>0)[k v/2+Φ(v)/v]. The limiting value at v→0 is Ga; testing v=sqrt(2G/k) gives a smaller value, so the minimum is attained at some v_c>0 and D_k=0 for x≤x_c. For x=x_c+h, testing v_c gives D_k≥h v_c. Conversely Φ≥0 forces every nonnegative-value opening on a bounded load interval to satisfy v≤2|x|/k, so D_k=O(h) just above x_c (D_k is locally Lipschitz as a supremum of these bounded-slope affine functions). Therefore the square root release changes as sqrt h, rather than Lipschitz. This concerns global static minimization; it is not a prediction of which metastable jump an actual specimen will take.

Run `python3 check.py | cmp - replay.txt` for an exact convex-envelope construction and one elastic snap diagnostic. This is a conceptual experiment-design theorem: unknown cohesive history, uncertain machine stiffness, incomplete force windows and traction hysteresis are not silently converted into the ideal observation. No priority or journal rank is asserted.
