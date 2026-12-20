# Sharp sup-norm recovery under fresh Gaussian noise, even against randomized pin procedures

Research note, author checked, not peer reviewed. This extends the [deterministic pin budget theorem](../optimal-finite-pinned-crack-scan/README.md) for the same one-dimensional AT2 damage-only model and fixed Hölder prior. This is independent measurement error in ideal pin energies, not a physical noise or apparatus model.

With n total readings (including repeat pins), independent Gaussian error of variance σ_obs²>0 on each reading, and loss E∥â−a∥∞, the minimax order as n→∞ for each fixed σ_obs is
```
(σ_obs² log n/n)^(β/(2β+5)).
```
The lower bound allows adaptive choices and external randomization. The noiseless finite-read lower order n^(-β) also holds for randomized policies. For expected L¹ loss the sharp minimax order is (σ_obs²/n)^(β/(2β+5)), without the logarithm. The upper bound for L¹ uses an average-residual estimator rather than the maximum residual.

## 1. Nonadaptive upper bound

Use a uniform grid of K pins, repeat each about n/K times, and average at each pin. The maximum absolute mean error has expected p-th power at most C_p(σ_obs² K log(2K)/n)^(p/2) for any fixed p>0 by the Gaussian tail union bound. Use a coefficient giving the best uniform fit to the averaged grid values in the supplied compact Hölder class. Its grid residual relative to the true data are bounded by twice the actual maximum mean error. The finite deterministic theorem applied to those K grid values bounds expected sup loss by
```
C( K^(−β) + (σ_obs² K log(2K)/n)^(β/(2β+4)) ).
```
Choose K of order (n/(σ_obs² log n))^(1/(2β+5)). Bounds for error beyond the small deterministic regime are absorbed by the fixed prior diameter.

## 2. Binary cells ensure that each observation can address only one unknown bit

Use K periodic equal cells and the smooth nonsymmetric template of the finite theorem, with modulation of size η K^(−β), cutting at a critical pin so a complete cell's transfer equals its reflected transfer. Choose its reference orientation or its reversal independently in each cell according to a fair bit. Any pin in cell i sees only the bit of that cell, since each complete traversed cell has the same monodromy P. More explicitly, if P=R_i L_i where L_i is the initial segment to the pin and R_i the remaining segment, its one-period transfer is L_i P^(K−1) R_i=(L_i P L_i^(-1))^K. Its positive/negative Floquet eigendirections are the same as in the periodically repeated microcell, so the exact pinned energy in that cell is precisely the microperiodic value of its chosen orientation at the corresponding pin. A boundary reading has no bit information.

The two values at any pin in a cell differ by at most C K^(−(β+2)). This uses the same absolute monodromy expansion as in the noise lower bound of the continuum note: reflection preserves the trace and the leading harmonic-mean entry and even p_12 terms vanish. The two full profiles within a cell have both sup separation ≥c K^(−β) and integral separation ≥c K^(−β)/K uniformly in the cut (the shape has no reflection center). Therefore estimating the full material to sup error below c K^(−β)/3 would allow **all** bits to be decoded, for example by picking the closer orientation on each cell. Likewise any incorrectly decoded bit in an L¹ nearest-orientation rule costs at least c K^(−β)/K in L¹.

## 3. Why the log factor survives adaptation for sup loss

Condition on the procedure's external seed. Its next location is then a function of the past. Conditional Gaussian likelihoods at the chosen locations depend on only the addressed bit. Therefore for the independent fair prior the posterior bits still factor given the complete transcript and seed (the fact that the same transcript determines the policy choices introduces no extra likelihood factor). Let `L_i` be the posterior log odds and (p_i=1/(1+e^{|L_i|})) its optimal error. Conditional success for all bits is at most ∏(1−p_i)≤exp(−∑p_i).

Let μ=C K^(−(β+2))/σ_obs. Given the actual bit vector and the past, a true-signed log-likelihood increment for the visited cell has nonnegative conditional mean at most μ²/2 and centered Gaussian variance at most μ². Its conditional calculation is the elementary log likelihood of two equal-variance normals; a boundary visit gives zero increment. With n_i visits to cell i, the centered sum is a martingale with second moment at most μ² E n_i. By Cauchy–Schwarz across K cells this yields
```
E ∑ |L_i| ≤ n μ²/2 + μ sqrt(K n).
```
This holds after averaging over bits, observations and seed; the seed need not have any specific distribution.

If the best joint decoding probability were ≥3/4, then with probability at least 2/3 one would have ∑p_i≤log 4 (otherwise the conditional success is ≤1/4). In that event at least half the cells have p_i≤2log(4)/K and therefore |L_i|≥log K−C, forcing E∑|L_i|≥c K log K. Thus joint success is bounded away from one when n μ²≤c' K log K for sufficiently small c'. With K a sufficiently large fixed multiple of (n/(σ_obs² log n))^(1/(2β+5)) this is satisfied for all large n at fixed σ_obs. Full-field sup loss has at least constant probability of order K^(−β), proving the desired minimax lower bound.

For an L¹ lower bound, instead take n μ²≤c K. The same log-odds expectation implies that on average a fixed fraction of the K bits have |L_i|≤1 (choose c small), hence posterior error bounded below by a positive constant. Summing cellwise L¹ loss and choosing K of order (n/σ_obs²)^(1/(2β+5)) gives the lower order stated; the sharp matching L¹ upper estimate is given below. In the noiseless case take K=2n and the same independent prior: even a genie revealing a bit on each visit cannot affect the other unread bits. At least half remain independent fair bits, yielding the claimed randomized noiseless lower bound under either loss.

## 4. The logarithm is unnecessary for L¹ loss

We first prove a deterministic averaged-residual estimate. Compare two admissible weights that fit an equally spaced K-pin grid with mean absolute discrepancy between their predicted values at most ε. Reuse the candidate resistance coordinate y and the difference equation
```
−λ l_yy = (2/λ)(R²E_2²−E_1²)+R d_2 l_y−(λ/2)l_y²−d_2 R_y.
```
The transformed mesh intervals I_i are quasi-uniform of width r=1/K up to fixed factors. On them the uniform Hölder bound of l_y gives ∫|l_y|≤C(ε/r + r^β) by using each secant and summing; ∫|l|≤C(ε+r), and the quadratic term is bounded by the same derivative integral times a fixed uniform derivative bound. Here |l| on nodes is ≤C times the absolute data discrepancies. When ε+r is small, `∥R−1∥∞` is uniformly small: use the bound on ∫|l| plus the uniform Lipschitz bound of l to obtain a small sup difference in the input curves, and then the complete-scan stability theorem. This qualitative smallness suffices below. Otherwise, since ε/r²+r^β is bounded below by a prior-dependent constant, the final estimate is trivial by the prior diameter.

For each interval define r_i as the average of R. For the ordinary **unnormalized** hat φ_i at the left endpoint of I_i, let θ_i∈[−1,1] be the divided difference of |r−1| between r_{i−1},r_i (if they coincide take a subgradient). Put Φ=∑ θ_i φ_i, so |Φ|≤1. The grid structure gives:
- At each point in the support of φ_i, `(R−1)θ_i = |R−1| + O(r^β)`, since both adjacent interval averages are within C r^β of R there; if they and R are not on the same side of 1, the discrepancy is bounded by that local oscillation.
- The distribution `Φ''` uses only node masses, each bounded by C/r. Consequently `|∫l Φ''|≤C ε/r²`.
- Since `∫R_y φ_i = r_i−r_(i−1)`, discrete summation by parts gives
```
∫d_2 R_y Φ
 = ∑ d_2(y_i) (|r_i−1|−|r_(i−1)−1|) + O(r^β)
 = −∫d_2' |R−1| + O(r^β).
```
For the first error bound, subtract d_2(y_i) in each hat, then subtract R(y_i) and integrate by parts: the derivative of the coefficient-difference times an unnormalized hat has L¹ norm O(r), and Hölder oscillation is O(r^β). The second estimate follows by replacing |r_i−1| by |R−1| within its interval.

Now the combined main source and drift in the tested difference equation are, up to O(ε+r^β), the integral of |R−1| with coefficient
```
(2/λ)(R+1) E_2² + (d_2)_y
   = (1/λ)(2E_2²+2R a_2²−R d_2²/2).
```
At R=1 its numerator equals 2z_(L,2) z_(R,2)+2a_2²≥4m², and it stays uniformly positive at the small ratio deviations already ensured. Hence comparison of the tested equation gives
```
∥a_1−a_2∥_1 ≤ C(ε/r²+r^β).
```
Equivalence of the x and y measures uses m≤a_1≤M. This is an average-residual estimate, not a conversion from the sup bound.

Use the same repeated grid, but choose a coefficient minimizing the **average absolute** residual of the empirical means. Its true-candidate mean discrepancy has expectation ≤C σ_obs sqrt(K/n), without a Gaussian maximum. Apply the estimate with r=1/K to obtain expected L¹ loss ≤C(K^(-β)+K²σ_obs sqrt(K/n)). Choosing K of order (n/σ_obs²)^(1/(2β+5)) gives the matching upper order.

## Replay and scope

Run `python3 check.py | cmp - replay.txt`. It verifies in rational examples the product posterior factorization, the signed grid drift summation, and the arithmetic of the two Gaussian count scales. Actual independence of fresh readings is assumed; repeated reads with a persistent spatial bias do not average under this model. Nothing here claims that a phase-field parameter can be pinned and observed with independent Gaussian noise in a physical apparatus.
