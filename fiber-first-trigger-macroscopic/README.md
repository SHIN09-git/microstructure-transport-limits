# Microscopic propagation and macroscopic first-trigger failure separate at the disorder crossover

Analytic note, author self-check. We continue the [first-avalanche edge laws](../fiber-first-avalanche-edge-laws/README.md) for the rigid-plate spring geometry in [Kun et al.](https://arxiv.org/abs/2409.19159). [Allan, Danku and Kun (2026)](https://doi.org/10.1103/q77t-gl9f) motivate the mixed-disorder finite-size question. Their full paper was not available for overlap checking. This result concerns failure triggered by the **first** fiber under force control, not the load/survival fraction at eventual final failure, a claimed match to their definition of phase boundary, or actual material failure probability.

## Two ordered limits, with one genuinely macroscopic

Let a>0 be the lower endpoint of the independent strain thresholds and g a density continuous and positive from the right there. For N fibers, let offsets be b_max U/√N where U is independent uniform on [0,1]; put H=b b_max², with b=(2a+a²)/(2(1+a)). No material constants change after initiation. For every fixed H, first take N→∞. The limiting thresholds in s=N(τ−a) have Poisson intensity λ_H(s)=g(a) min(1,sqrt(s/H)), or constant g(a) when H=0. The associated first-burst queue processes consecutive windows of physical s-length a, starting at its first point; offspring counts in those windows are independent Poisson conditional on the first point. Let S(H) be the probability this queue never empties, averaging over the first point. Put m₀=a g(a).

* If m₀≤1, the first avalanche has no positive macroscopic fraction with limiting positive probability.
* If m₀>1, for a sufficiently small fixed c>0,
     
      lim_N Pr(B_N≥cN) = S(H)>0 .
     
  For **uniform thresholds on [a,a+w] with w<a**, lim_N Pr(B_N=N)=S(H) also holds. This identifies a real all-fiber first trigger in this ideal model, not just a formal infinite queue.
* At H=0, S(0)=1−q, with q the smaller solution of q=exp[−m₀(1−q)]. For m₀>1, the large-H logarithmic rate of the crossover probability is
     
      lim_(H→∞) (−1/H) log S(H)
          = [1/6 − e^(−2)/2]/(a m₀²).
     
  In contrast, the limiting probability of merely reaching a second fiber is order H^(−1/3) from the first-edge result. The two probabilities have qualitatively different suppression. This is a **sequential** N-then-H limit, not a uniform claim for H=H_N.

## From a finite queue limit to macroscopic failure

The upper bound by S(H) follows from the established convergence for each fixed threshold on burst size and then letting that threshold grow. In particular all finite-H queue intensities are at most g(a), giving extinction when m₀≤1 by stochastic domination by critical or subcritical Poisson branching.

For the lower bridge when m₀>1, choose δ>0 small so near a, for all large N, the value g(a) with a small strict downward buffer times a(1−δ) exceeds one. The exact critical-strain formula gives τ=e+O_H(N⁻¹) uniformly and ∂e/∂τ=1+O_H(N⁻¹) there, with all offsets accounted for once τ≥a+C_H/N. Thus the threshold density has a near-g(a) lower bound on [a+C_H/N,a+δ₀] for fixed small δ₀. Meanwhile for all i≤cN, the equilibrium after hypothetically removing the first i has t_i−τ₁≥a(1−δ)i/N whenever τ₁ lies near a. This follows from the force balance: on a compact interval f(τ₁,X_j)=Kτ₁+O_H(N⁻¹) and f'_t(t,X_j)=K+O_H(N⁻¹). For sufficiently small c the remaining-force curve has already regained the imposed force within that interval, so the mean value theorem applies.

Condition on the minimum τ₁ with τ₁≤a+δ₀/2 (the exceptional probability is exponentially small). For i≤cN and Z_i the number of other thresholds by τ₁+a(1−δ)i/N, Z_i is binomial with N−1 trials and conditional mean ≥(1+γ)i−C'_H for some γ>0: apply the density lower bound to the interval above the minimum, omitting at most C_H/N and dividing by 1−F_N(τ₁). If the avalanche stops at i it has Z_i<i. Chernoff and the union bound over M≤i≤cN give probability ≤C exp(−κ M) for all M large at fixed H. Thus survival to a large fixed M and survival to cN differ by a term tending to zero as M→∞. Together with the finite-burst limit this proves the assertion. S(H)>0 since the first point has positive probability to occur after H, when all the offspring means equal m₀>1.

For uniform [a,a+w] with w<a, the aligned deterministic surviving force at elongation t in [a,a+w] is K t(a+w−t)/w, strictly less than K a for every t>a; it is zero after a+w. The empirical pre-break force is uniformly close to that curve away from a, by uniform empirical-CDF convergence plus f(t,X)=Kt+O_H(N⁻¹) and the uniform threshold shifts O_H(N⁻¹). Consider the first cN ordered thresholds. With probability tending to one τ_(ceil(cN))≥a+δ₁ for some δ₁>0, by the empirical CDF or a binomial concentration bound. On the full remaining window the empirical pre-break force is now below the original imposed force with probability tending to one by a positive uniform gap. Hence no arrest after reaching cN, yielding the full-collapse statement. This use of uniform thresholds is important; a material with a later force recovery need not fail completely in the first avalanche.

## Sharp exponential cost for large H

In scaled s/H time y put λ(y)=g(a) min(1,sqrt y), L(y)=∫₀ʸ λ, and y_c=m₀^(−2). Conditional on first point at H y, the service count from a window of length a has mean μ_i which increases with i. Up to scaled y_c, μ_i≤1. Compare their product Poisson law with independent Pois(1). If the queue stays alive, A_i=∑_(j≤i)(Z_j−1)≥0 on all these q windows. The log-likelihood ratio is
     
      −∑_(i≤q) I(μ_i) + ∑_(i≤q) (Z_i−1) log μ_i,
      I(μ) = μ−1−log μ .
     
The last sum is ≤0 by summation by parts (log μ_i is nonpositive and nondecreasing). Thus for any fixed y>0 the conditional survival log upper rate is given by
     
      C(y)= (1/a) ∫_y^y_c I(a λ(v)) dv        for y<y_c,
      C(y)=0                                 otherwise.
     
The logarithmic singularity at zero is integrable. If y≥y_c the trivial upper bound is enough.

For the matching lower bound fix 0<y<y_c and consider only the q full subcritical windows. Under the independent unit-mean reference require A_q=0, all prefix sums nonnegative and max_i A_i≤q^(2/3). This event has probability at least a fixed inverse polynomial in q: sum Poisson(q) equals q with probability of order q^(−1/2), at least one cyclic rotation of any zero-sum sequence has nonnegative partial sums, and the unconstrained supremum tail above q^(2/3) is exp(−Ω(q^(1/3))) up to a polynomial factor by Chernoff. Thus on this event the log-likelihood is ≥−∑ I(μ_i)−O(q^(2/3)), since μ_1 is bounded away from zero. After those q windows, require each of the next O(ΔH) windows to have at least one arrival until scaled time y_c+Δ<1. This costs at most exp(−C ΔH−O(1)), with C bounded as Δ↓0. From there the offspring means are all at least 1+κ(Δ); homogeneous supercritical branching has a fixed positive survival probability for this fixed Δ. Let Δ↓0 after H→∞ to obtain the conditional rate C(y). For y>y_c, comparison already gives a bounded positive probability. The lower argument needs no claim at y=0 or y=y_c.

The scaled first point at y carries exponential wait cost L(y). The conditional survival probability is nondecreasing in its start y by a Poisson comparison in every window. Partition a finite y interval into bins and upper-bound each by its right-endpoint survival times left-endpoint first-point survival. Include the tail beyond a large endpoint, whose wait cost grows indefinitely. Then shrink the bin width; C is continuous even at zero. A matching lower bound uses a bin with positive left endpoint and the conditional lower bound there; the probability of its first-point interval has exponent equal to the left-endpoint wait cost. This proves the unconditional rate inf_y [L(y)+C(y)].

On 0<y<y_c the derivative of this objective is [1+log(a λ(y))]/a; past y_c it is λ(y)>0. The unique minimum occurs at y*=e^(−2)y_c. Writing v=y/y_c, the scaled antiderivative of I within the subcritical region is −(v/2)log(v)−v/2+(2/3)v^(3/2), and L(y*) cancels its last term there. This yields the claimed [1/6−e^(−2)/2]/(a m₀²). The initial fibers that lead to a macroscopic failure need not simply wait until the local offspring mean reaches one; the most likely start in this limit is strictly earlier.

## Replay and scope

Run `python3 check.py | cmp - replay.txt`. The checker compares the closed rate to independent quadrature and checks the homogeneous endpoint and a conditional finite-window model. It supplies no material calibration or experimental validation.
