# Hard-trap lifetime from phase labels with unknown bounded positioning error

Research draft, author-side checked. The [adaptive safe-ball phase probe](../ct-hardtrap-adaptive-phase-only/README.md) remains valid if each intended spatial read can be displaced by an unobserved amount at most sigma, including a static or adaptively chosen displacement. In the same two-sided rolling/smooth-distance model, choose the effective tolerance e=max(requested epsilon, C sigma). The method uses O(log(1/e)) adaptive local phase reads per simulated lifetime in the bounded-jitter/no-flip case and gives O(e) mean bias. The sigma floor is sharp: even the entire adaptive data transcript cannot resolve order-sigma changes of true lifetime without calibration in the bounded-but-unknown displacement model. This is a phase oracle with bounded read-location error; it is not blur deconvolution or a theorem for calibrated stochastic jitter.

## Robust six-direction bracket

Use dyadic radii h in [h_min,h_0] as in the parent, with h_0<=rho/8 and h_min>e/2. Choose the universal factor C at least 64, so h>=32 sigma for every queried radius. Let Q(h) be the OR of the six (possibly displaced) phase reads centered at intended positions x±h e_j. If x is outside the trap E at distance d:
- A hit implies d<=h+sigma<=33h/32, by the triangle inequality.
- If d<=h/3, one of the inward probes of the parent is inside the tangent interior ball with penetration at least 7h/72. Indeed the squared radial margin is >=(7/36)rho h, using h<=rho/8 and v·n>1/2; divide by at most 2rho. An error at most h/32 cannot remove it from that ball. Thus a miss still certifies d>h/3.

No regularity or independence is required of the shifts for these two implications. For the initial phase read, an observed solid label from an actual outside start certifies d<=sigma, so stopping immediately incurs only O(sigma) mean error by the hitting barrier. Conversely, an actual inside start that reads fluid must be within sigma of the boundary. In the signed-distance tube its outward distance is in [−sigma,0]; the same penetration inequality then holds for a minimum-radius inward query (the squared expression increases up to d=h/3 in this range), so the algorithm stops without taking an unsafe step. Properly inside starts cannot read fluid under this bounded-error model. This handles starting classification separately from the outside distance bracketing.

A miss at h and hit at 2h now place d in (h/3,33h/16]. The same step radius h/6 is still safe and bounded below by a fixed fraction of d. After the Brownian ball exit the next distance lies in (h/6,33h/16+h/6]. With robust criteria h/8 is a forced miss (including its possible radial error), and 8h is a forced hit if it is not clipped; the adjacent dyadic bracket update and constant-size label count therefore persist. Far-mode and bootstrap are unchanged apart from the robust upper distance. A minimum-scale hit can stop at actual outside distance at most 33h_min/32<=33e/32. The log-drift and residual-time proof thus gives logarithmic expected reads and O(e) bias. This argument simulates Brownian locations exactly; the displacement error is at the material query, not an extra perturbation of every simulated jump.

## Add independent flips, if present

Each intended query may also use repetitions and majority vote with a fresh flip probability bounded by (1−g)/2. A robust-solid direction in the second implication has the same true label under every allowed positioning error; when d>h+sigma every direction is robust-fluid. A repeated read near the ambiguous margin may yield either label without invalidating either certified implication. It therefore suffices to union-bound the majority errors on *robust* scores, conditional on actual shifts, with fresh flips independent of the current shift (or with the same uniform conditional success bound). One need not assume repeated ambiguous reads share a position or even a true label. The same applies to robust initial classifications at distance exceeding sigma. With step and elapsed-time truncation as in the parent, the conservative expected count is O(g^-2 log²(1/e)) and the mean error remains O(e). No such claim is made for a shift that can depend on the fresh flip outcome, for correlated flips, or for an unknown error bound.

## A sharp information floor

For a slab E_a={0<=x<=a} in the unit torus, the true lifetime from a uniform torus start is
\[
 \tau_a=(1-a)^3/(12D_0).
\]
Take two values a,a+Delta with a bounded away from 0 and 1, Delta=sigma/2 small. On the second material use a **fixed spatial calibration map**, equal to the identity on the transverse coordinates, whose x-map is the increasing piecewise-affine periodic map taking 0 to 0, a to a+Delta and 1 to 1. Its uniform displacement is at most Delta and its inverse exists. At every intended point the label of E_{a+Delta} under this map is exactly the label of E_a under an identity map. Even infinitely many adaptive intended locations yield the same transcript distribution, also if the same fresh independent flips are added afterwards. Both have planar walls with the same declared regularity lower bounds. Yet their exact lifetimes differ by c_a sigma+O(sigma²), with c_a>0. Thus worst-case error cannot be o(sigma) without additional calibrated position information. A single unknown **rigid translation** would not establish this lower bound (the mean is translation invariant); the crucial permitted uncertainty here is a bounded unknown spatial distortion. The scope is also different from known Gaussian jitter, where measured probabilities can carry sub-scale information.

No physical stage uncertainty or accessible image quality has been measured. The supplied exact checker verifies the geometric margins and slab lifetime change used in the proof.

    sha256sum -c SHA256SUMS
    python3 check.py | cmp - replay.txt
