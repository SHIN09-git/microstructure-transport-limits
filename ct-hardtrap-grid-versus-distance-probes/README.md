# Positive measurement for a hard-trap lifetime: phase grids versus distance probes

Research draft, author-side checked. For Brownian absorption by a solid with a known rolling-ball scale, checking phase only on a time grid overestimates mean lifetime by O(sqrt(h)), with a matching flat-slab example. On the same example the naive single-term dyadic debiasing of these grids cannot have both finite variance and finite expected work. In contrast an ideal constant-factor distance-to-solid probe permits distance-adaptive Brownian ball exits with O(log(1/epsilon)) expected probes to achieve O(epsilon) bias. These are model-time sampling statements, not radiographic voxel resolution, effect of label noise, or a general lower bound on all phase-query strategies.

## 1. Setting and a near-boundary barrier

On the unit three-torus let E be a closed absorbing phase, and X Brownian motion with generator D_0 Delta. The true lifetime T is the first contact with E, including at time zero. Assume a uniform **interior** rolling ball radius rho>0 at its boundary for the grid result. For the distance-adaptive result additionally assume the exterior distance d(x,E) has Lipschitz gradient bounded by C/rho in the outside tube d<rho/4 (the usual smooth positive-reach situation). No navigability of a finite voxel skeleton is assumed.

A fixed interior ball and the strictly positive one-step torus heat kernel give a uniform geometric tail on the true lifetime from any starting point (at each fixed time spacing the probability to have hit that ball is bounded away from zero). Also
\[
 \mathbb{E}_xT\le C_{\rho,D_0}\,d(x,E)
\]
for outside x. For d small choose an interior ball tangent at a closest boundary point. Its center is at distance at most rho+d from x. In the annulus of radii rho and 2rho about that center, the probability of exiting the outer surface first is O(d/rho) and the mean time to either surface is O(rho d/D_0). These follow from the radial harmonic and Poisson equations. On an outer exit use the uniform global mean bound; for d bounded below use that bound directly. The argument does not require regularity of all distant boundary components.

## 2. Phase-only time grid

Check the label at time zero and then at grids spaced by h, with optional independent uniform random offset in [0,h). Let T_h be the first detected absorbent label. Couple with the same exact Brownian path, so T_h>=T. After true first contact at boundary y, consider the next grid instant at residual time theta∈(0,h]. An inward Gaussian displacement of size comparable to sqrt(D_0 theta) lies in the tangent interior ball with probability bounded below uniformly as long as h is at most a sufficiently small constant times rho²/D_0. This follows by restricting the inward component and the tangential norm to fixed bounded multiples of sqrt(D_0 theta). Strong Markov at the hit makes the same statement conditional on the entire previous history, including the residual time.

If the grid instant misses, wait for the next continuous hit, then try the next grid instant. The unconditional expected delay between such attempts is O(h+sqrt(h)): the failed sampled point is at expected distance at most O(sqrt(D_0 h)) from the last boundary point, so use the near-boundary barrier. The probability of needing the next attempt decreases geometrically by the uniform conditional success probability. Summing gives 0<=E(T_h−T)<=C sqrt(h) uniformly in the start; equality at a sample time does not cause a missed contact under closed-set membership. This controls the actual mean, not a fixed observation time only.

For sharpness take a flat periodic slab, with outside interval of length L in one coordinate and uniform initial position. At true boundary contact the residual time to the next shifted grid is uniform independently of the path. With probability bounded below it lies in [h/2,h], and the sample overshoots outward into the fluid by a distance comparable to sqrt(h). The new **continuous** mean hitting time from there is x(L−x)/(2D_0), comparable to sqrt(h); a later discrete hit cannot precede it. This yields a matching mean bias lower bound on this example for the uniformly shifted grid.

### Why a naive debiasing does not fix the cost

Couple a coarse grid h to its nested refinement h/2 using one common random phase modulo each interval. On the slab choose coarse residual after true contact in [3h/4,7h/8]. The fine grid then checks first at a time in [h/4,3h/8]. With uniformly positive probability it sees an inward overshoot while the coarse instant sees an outward overshoot of depth comparable to sqrt(h), by two successive Gaussian steps conditioned on the true hit. Fine stopping precedes the coarse sample, and thereafter coarse detection is no earlier than the next continuous hit. In the flat complement the continuous hitting-time second moment at distance x from one endpoint is
\[
 u_2(x)=D_0^{-2}(x^4/12-Lx^3/6+L^3x/12),
\]
which is bounded below by a positive constant times the distance to the nearest endpoint. Thus the single coupled increment Delta_j=T_{h_j}−T_{h_{j+1}} obeys E Delta_j²>=c sqrt(h_j). For actual sequential phase-grid queries its per-level expected work is at least c/h_j, since the mean true lifetime is bounded below on the slab.

A single-term randomized dyadic correction drawing level j with probabilities p_j and returning Delta_j/p_j cannot have both finite second moment and finite expected phase-grid work: it would require finiteness of both Σ E Delta_j² / p_j and Σ p_j E work_j, whereas Cauchy–Schwarz lower bounds their product by the square of Σ sqrt(E Delta_j² E work_j), which diverges. The same obstruction holds when added to or subtracted from a finite-variance base estimator. This does not rule out a different coupling, a geometry-aware correction, or arbitrary adaptive phase queries.

## 3. Distance-adaptive approximation

Suppose instead that the probe returns a constant-factor distance d<=hat d<=K d at each queried point, for fixed K. At an outside point use the exact Brownian exit from the Euclidean ball of radius min(hat d/(2K),rho/8), inside the pore and inside the torus injectivity radius. Initialize in the intended start distribution, and stop before the next jump when hat d<=epsilon. Starting inside E is treated as exact time zero. Ball exit position is uniform on the sphere independently of its exit time, by rotation invariance, with the standard rescaled first-exit-time distribution from the ball center. Thus the sum of those exit times couples exactly below the true lifetime; residual mean is at most C epsilon by the barrier, and the second moment is bounded by that of the true lifetime.

For expected work, when the distance d is small but above the stop threshold the ball radius is a d with 1/(2K)<=a<=1/2. In the clear tubular neighborhood,
\[
 \log d(X_{\mathrm{exit}})-\log d
   =\log(1+a\, \mathbf n\cdot \omega+O(d/\rho)).
\]
The uniform angular variable omega has zero mean in each direction. Strict Jensen gives a negative drift bounded away from zero as a ranges over [1/(2K),1/2]; take the near-wall region sufficiently thin so the O(d/rho) term preserves it. Away from it the expected exit time of each attempted ball is bounded below (in three dimensions r²/(6D_0)), while their total time is no more than the true lifetime. Hence the expected number of away-steps is bounded uniformly in epsilon. The distance changes by at most half its value in any jump, so the logarithmic changes of away-steps are bounded. Until stopping, or at the last position, d>=epsilon/(2K) unless there were no jumps and the initial point already stopped. Summing the log drift stopped after n jumps and letting n grow bounds the expected near-wall steps by O(log(1/epsilon)) plus the expected away-steps. This also proves almost-sure termination. The stated logarithmic work is per simulated lifetime; ordinary independent sampling is still needed to estimate its expectation.

Discrete killing and walk-on-spheres have extensive precedents: see [Gobet on weak approximation of killed diffusions](https://www.sciencedirect.com/science/article/pii/S030441499900109X), [Müller's original continuous Monte Carlo work](https://www.cs.fsu.edu/~mascagni/Muller_1956_Annals_Mathematical_Statistics.pdf), and [Binder–Braverman on walk-on-spheres convergence](https://arxiv.org/abs/0810.3343). The comparison here is specifically for porous hard-trap mean readout, includes the long-time mean issue and the failure of this particular straight debiasing, and uses no measured dataset. The accompanying exact checker illustrates the radial and one-dimensional moment identities used in the proof.

    sha256sum -c SHA256SUMS
    python3 check.py | cmp - replay.txt
