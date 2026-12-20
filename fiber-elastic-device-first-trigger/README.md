# Finite loading-device stiffness changes the first-trigger criterion

Author self-check, continuing the [rigid-force edge law](../fiber-first-avalanche-edge-laws/README.md) and [macroscopic first-trigger crossover](../fiber-first-trigger-macroscopic/README.md) for the misaligned global-sharing spring geometry. Model prediction, not an instrument calibration or experimental validation; no claim that the general stabilizing effect of machine stiffness is new. The contribution is an explicit parameter substitution for the entire fixed-size and macroscopic crossover, including the sharp exponential cost, and a numerical check of the spring equations.

## Series spring and fixed total displacement during a burst

Place a linear loading device of stiffness K_L in series with an N-fiber bundle; K is the individual fiber constant from the earlier geometry. During a burst hold the total displacement of device plus specimen fixed. If bundle elongation just before the burst is τ₁ and bundle force is F₀, then the new equilibrium t_i after hypothetically deleting i smallest thresholds obeys
     
     F_i(t_i)+K_L t_i = F₀+K_L τ₁.
     
This includes force control as the K_L=0 limiting equation; physical force control can be imposed directly. Put κ_N=K_L/(N K) and assume κ_N→κ≥0. The mean-value transfer gives
     
     t_i−τ₁ = ∑_(j≤i) f(τ₁,x_j) / [K_L+∑_(j>i) f'_t(ξ_i,x_j)].
     
In the fixed-geometry edge law its only effect for each fixed avalanche size is to replace J by f(a,0)/[E f'_t(a,X)+Kκ]. Thus the powers of N are unchanged, while an m-fiber tail prefactor is multiplied by [E f'_t/(E f'_t+Kκ)]^(m−1).

## Shrinking offsets and macroscopic transition

With offsets X=b_max U/√N and H=b b_max² fixed, the limiting Poisson threshold process remains exactly the same, while every service step changes from length a to
     
     d=a/(1+κ).
     
The linear machine contribution enters only the load-balance slope, not the threshold distribution. Thus define m_κ=d g(a). The first-trigger probability reaching a small fixed fraction is still the probability S_κ(H) of infinite survival in the inhomogeneous Poisson queue, but now positive iff m_κ>1, equivalently κ<a g(a)−1. The finite-to-macroscopic bridge in the preceding note works without change in its binomial argument: for small i/N the difference t_i−τ₁ is bounded below by (1−δ)d i/N, and the local conditional density is still near g(a). If m_κ≤1, homogeneous Poisson comparison gives extinction. These conclusions concern the first trigger at fixed total device displacement, not a rate-dependent apparatus.

For uniform e on [a,a+w] and κ<a/w−1, the macroscopic burst reaches the whole bundle with the same limiting probability. In units of K the aligned surviving-force-plus-device curve for t∈[a,a+w] is t(a+w−t)/w+κt, strictly decreasing from (1+κ)a under this condition; empirical convergence and the same gap argument from the prior note rule out later arrest before the last threshold. A nonuniform law can instead admit later recovery.

At m_κ>1 the large-H logarithmic rate from the preceding proof, with service length d, is
     
     lim_(H→∞) −H⁻¹ log S_κ(H) = [1/6−e^(−2)/2]/[d (d g(a))²].
     
For fixed a and g(a) this increases as (1+κ)^3. The optimization uses local critical scaled position [d g(a)]⁻² and optimal trigger position e^(−2) times that position, so the formula is valid only on the supercritical side and in the stated sequential N-then-H limit. No uniform limit as κ approaches its critical value is claimed. For a fixed physical device with K_L not growing with N, κ_N→0: the stiffness crossover studied here requires total device stiffness comparable with aggregate per-fiber slope.

## Reproduce a synthetic check of the full force equations

`OPENBLAS_NUM_THREADS=1 python3 check.py | cmp - replay.txt` using Python and NumPy 2.3.5. The printed triples count first bursts reaching two fibers, reaching floor(0.05N) fibers, and breaking all fibers, in 1,024 seeded trials per row at N=4096, a=1 and w=1/2. Next to these are the ideal Poisson-queue limits for continuation and macroscopic survival (not fit to the trials). Simulation comparisons use the true misaligned f, not the asymptotic queue update.

An O(N log N) screening step precedes direct floating summation near overlapping intervals. If z=x² and A=(1+t)⁻², write f(t,x)/K=t−h_t(z) where h_t(z)=sqrt((1+z)/(1+A z))−1. Direct differentiation gives h'_t(0)=(1−A)/2 and −1≤h''_t(z)≤0 on z≥0. Thus
     
     (1−A)z/2−z²/2 ≤ h_t(z) ≤ (1−A)z/2.
     
Sort thresholds and use suffix sums of z and z² to obtain bounds on each prospective surviving force; add the identical device force. Overlapping rows are checked by direct floating sum. A numerical margin pad is used for detection, not a verified floating-point enclosure; the replay reports any sum within the pad, rather than claiming formal floating certification. Limiting queue calculations use quadrature and truncate Poisson count/queue tails, so illustrative only. Finite-N deviations include sampling variation and finite-size effects; in particular finite-N whole collapse in the critical case does not contradict its zero limiting probability.
