# Phase-only adaptive safe balls for hard-trap lifetime

Research draft, author-side checked. An ideal adaptive binary phase probe can obtain the logarithmic simulation cost of a distance probe, **without being handed a signed distance or a segmented image**, provided the interface has a known two-sided rolling scale and a controlled exterior distance gradient. The method uses six spatial labels at a few dyadic radii near each successive Brownian location. Expected noiseless reads are O(log(1/epsilon)) per simulated hard-trap lifetime with O(epsilon) mean bias. With fresh independent symmetric label flips bounded away from pattern blindness, an explicit conservative variant uses expected O(g^-2 log²(1/epsilon)) reads and retains that bias order. This is a point-label oracle on a known torus, not a strategy guaranteed for CT blur, correlated errors, unidentified interface scale or unknown sample positioning.

The [fixed-time phase-grid comparison](../ct-hardtrap-grid-versus-distance-probes/README.md) already proved O(sqrt(h)) bias for regular fixed time stepping and logarithmic walk-on-spheres cost when a distance oracle is supplied. The distinction here is that a few **adaptive spatial offsets** let binary labels substitute for the distance oracle. It does not contradict the fixed-time lower example or its specified dyadic coupling obstruction.

## 1. Six bits give a certified distance bracket

Let E be the solid, x in its pore, and d=dist(x,E). In a sufficiently small outer tube use the (unique) closest point y and outward normal n with x=y+d n, and assume the tangent ball of radius rho centered at y−rho n lies in E. This is guaranteed by the stated two-sided rolling geometry; also assume the distance outside has the usual Lipschitz gradient bound there, as in the distance-walk comparison. Use h_0<=rho/8 and cap it well below the torus injectivity radius. Let Q(h) be the OR of the six solid labels at x±h e_j, j=1,2,3. Two implications suffice:
- If Q(h) is a hit then d<=h.
- If d<=h/3 then Q(h) is a hit, so a miss certifies d>h/3.

For the second implication use a direction v among the six with v·n>=1/sqrt(3)>1/2; the inward candidate is x−h v. Its squared distance to the tangent center minus rho² is
\[
 2\rho d+d^2+h^2-2h(d+\rho)(v\cdot n)
 \le \rho h(2/3+(10/9)(h/\rho)-1)<0 .
\]
Under the premise the nearest-point geometry is within the required tube. A point outside that tube can only make the implication vacuous. The bit Q(h) is **not assumed monotone** at ambiguous radii.

Choose dyadic scales down to h_min<=epsilon with h_min>epsilon/2. A hit at h_min certifies proximity and stops the approximate trajectory. A miss at h_0 places the point in far mode with safe radius h_0/6. Otherwise keep a lower missed radius and an upper hit radius and binary search their integer dyadic indices until adjacent. This never assumes monotonicity: every maintained miss independently supplies a valid lower distance bound, and every maintained hit supplies a valid upper distance bound. Adjacent scales h and 2h give d in (h/3,2h], and safe ball radius h/6 in [d/12,d/2]. The initial bracket uses O(log log(h_0/epsilon)) scale tests. An initial phase check handles points in the solid and returns time zero there.

## 2. Constant-cost warm start after any Brownian ball exit

Simulate the exact Brownian exit position and time from each chosen ball, starting at its center. In near mode with missed scale h and hit scale 2h the next distance satisfies
\[
 h/6<d_{\rm new}\le 13h/6
\]
by the distance Lipschitz bound. Hence h/8 is a forced miss and 8h is a forced hit when these radii are in the allowed range. Test only their seven intermediate/neighborhood dyadic scales (h/8 through 8h inclusive), clipping to [h_min,h_0]. If the lower end clips, a hit there stops; if the upper end clips, a miss there puts the point in far mode. Otherwise the finite list supplies a miss and a larger hit, hence an adjacent bracket: a list with first element miss and last element hit must contain such a transition even if there are other nonmonotone switches. In far mode a step of radius h_0/6 leaves distance greater than h_0/6, giving a forced miss at h_0/8 if that scale is allowed; the same constant-size list triggers near mode, far mode or a stop. Thus after bootstrap each step takes a bounded number of new labels, independent of epsilon. All radii are safe on the noiseless path.

## 3. Bias and expected labels

The Brownian-ball coupling from the distance-probe comparison applies verbatim to these radii. At a near point the radius ratio is in [1/12,1/2]; uniform spherical exit direction gives strictly negative mean change of log distance, up to the controlled O(d/rho) Taylor error. Away from that thin tube each attempted radius is bounded below, so expected away-step count is uniformly finite by the true mean lifetime bound and the duration of each Brownian ball exit. Before the terminal step and at its end the distance cannot be less than a constant times h_min (unless the initial point was already stopped): the lower certificate is at least h_min/3 before the step and drops by at most a factor of two. The same stopped log-drift estimate therefore yields O(log(1/epsilon)) expected steps, and the warm start gives that many labels in expectation including bootstrap. At the terminal query d<=h_min, the remaining expected true lifetime is O(epsilon) by the interior-ball hitting barrier. The algorithm's estimate counts times of exact in-ball exits and is biased below the true mean by at most this residual loss. This is an expected-label bound per simulated trajectory, not per complete high-precision estimation of a mean.

## 4. Conservative independent-noise version

Assume every read has an independent fresh symmetric error rate at most (1−g)/2, g>0 known. At each queried point use a majority of O(g^-2 log(B/eta)) repeated labels. Cap the number of scale-update steps by B (including a bootstrap allowance), and clip the elapsed time to T_cap. Uniform ideal-step expectation O(log(1/epsilon)) and Markov allow B=O(log(1/epsilon)/eta); by coupling the queried path up to its first incorrect majority and a conditional union bound on at most O(B) point scores, the probability of any such error before the cap is O(eta). The true lifetime has a uniform exponential tail from the fixed interior rolling ball, so T_cap=O(log(1/epsilon)) suffices for its mean clipping error O(epsilon). Choose eta comparable to epsilon/T_cap. Then truncation or wrong labels contribute at most O(eta T_cap) to absolute bias by bounded outcomes, while the correct ideal path retains its earlier O(epsilon) bias.

The expected number of queried point scores before repeated-label amplification is at most the ideal expected count plus O(eta B)=O(log(1/epsilon)). The repetition count is O(g^-2 log(1/epsilon)), giving the stated conservative expected cost. On an internally inconsistent bracket one may stop and output any value in [0,T_cap]; this falls under the same error event. Independent refreshed errors and known gap are essential to this argument; it offers no guarantee against a fixed misclassified film, common coordinate drift or a blind sensor.

## Scope and checks

This uses classical walk-on-spheres after a new elementary transfer from phase bits to a safe radius in the stated rolling-ball model. See [Müller](https://www.cs.fsu.edu/~mascagni/Muller_1956_Annals_Mathematical_Statistics.pdf) and [Binder–Braverman](https://arxiv.org/abs/0810.3343) for the broader Brownian simulation method. It assumes exact Brownian in-ball timing and measures labels rather than compute costs; finite contrast and partially absorbing surfaces would need a different boundary event. The supplied checker reproduces the rational containment and dyadic update inequalities. No instrument or experimental specimen is claimed.

    sha256sum -c SHA256SUMS
    python3 check.py | cmp - replay.txt
