# Exponential angular crossover in a layered periodic interface cell

Research note, author checked; no priority, peer review, or measured accuracy claimed. This extends the [endpoint-rate note](../endpoint-interface-cell-cost/README.md) for one special geometry. It concerns a dimensionless scalar cell energy, not full fracture, and does not turn angular slope data at a fixed regularization into a practical inverse measurement.

Let the weight a depend on x_1 only, with essential range bounded by 0<m=ess inf a≤M=ess sup a<∞. No smoothness is assumed. Let E_p be the periodic scalar cell energy of the preceding note. Set B_ε(t)=E_{1+ε}(e_1+t e_2). For each fixed λ>0,
```
lim_(ε↓0) B'_ε(exp(−λ/ε)) = H(λ)
 = ∫_0^1 sqrt( max{ (a(x)e^(−λ))²−m², 0 } ) dx.
```
Convergence is uniform on compact subintervals of (0,∞). This gives a nonzero slope precisely for λ<log(M/m) when the interval is nonempty. For λ>log(M/m), the derivative has the sharper relation ε log B'_ε(exp(−λ/ε)) → log(M/m)−λ. Equality at the threshold is included only in the vanishing-limit statement. The theorem concerns directional slopes of the unnormalized cell E_p(e_1+t e_2), not a claim on an energy difference at this exponentially small angle.

## Reduction and bounds

Average competitors in the transverse variables by convexity. Then the field is (x(s),t) in the first two directions with ∫x=1, and minimize ∫a(s)(x(s)²+t²)^((1+ε)/2). For each t>0 the stationarity condition is
```
J = a x (x²+t²)^((ε−1)/2),   ∫x=1 .
```
Its right side monotonically increases from −∞ to ∞ in x, so the unique positive multiplier giving mean one is found by scalar monotonicity; x is positive. For fixed ε and t>0, strict monotonicity and the bounded essential range of a give continuity of solution and multiplier in t (or apply implicit differentiation under the integral on compact t intervals, with x uniformly in a compact positive interval). Differentiating the minimized energy gives
```
B'_ε(t)=(1+ε)∫a t (x²+t²)^((ε−1)/2);
```
the x derivative integrates to zero because its multiplier is constant and ∫x=1.

Take ε<1 and t=exp(−λ/ε). Since J≤a x^ε, J≤(∫a^(−1/ε))^(−ε)→m by the essential-infimum characterization through L^q norms. Conversely, if J≤m−c along a subsequence, choose L so large that (1+1/L²)^(-1/2)>1−c/(2m). On the set x≥Lt the multiplier equation implies x^ε≤(m−c)/(m−c/2)<1; outside it x≤Lt. Both bounds converge to zero, contradicting ∫x=1. Thus J→m.

Write y=x/t and b=a e^(−λ). At fixed x_1 we have J/b=y(1+y²)^((ε−1)/2). If m/b<1, monotone bracketing by finite y gives y→(m/b)/sqrt(1−(m/b)²). If m/b≥1, finite y cannot reach this limit and y→∞, also in the equality case. The derivative integrand divided by 1+ε is b(1+y²)^((ε−1)/2); it is bounded by M and converges pointwise to the stated positive part. Domination proves convergence. Since each energy B_ε is convex, its derivative is monotone in t; as a function of λ the scaled derivative is therefore nonincreasing. A finite monotone grid and continuity of H by domination give local uniform convergence.

For λ>log(M/m), J→m and y≥(J/a)^(1/ε)/t imply y≥exp(c/ε) uniformly for some c>0. Therefore (1+y²)^((ε−1)/2)=y^(ε−1)(1+o(1)) uniformly, and from the multiplier equation x=(J/a)^(1/ε)(1+o(1)) uniformly: the log correction before division by ε is O(exp(−2c/ε)). Substitution yields B'_ε(t)=(1+o(1))(1+ε)t J^((ε−1)/ε)∫a^(1/ε). The essential-supremum L^q limit proves the asserted logarithmic decay.

## An exact inverse consequence of the whole limiting curve

In addition to the energy E_1(e_1)=m (by transverse averaging and localization to near-minimum layers, not requiring a minimum point), the continuum of exact limiting slopes H determines the distribution of a in the cell, not its spatial order. Let μ denote the probability law of z=a². For y>m² put G(y)=(sqrt(y)/m) H(log(sqrt(y)/m)). The theorem gives G(y)=∫ sqrt((z−y)_+) dμ. Tonelli followed by the elementary beta integral gives
```
∫_x^∞ G(y)/sqrt(y−x) dy = (π/2) ∫ (z−x)_+ dμ(z),    x>m².
```
The right derivative in x recovers −(π/2) μ((x,∞)); the remaining mass at m² is given by probability normalization. The slopes are exponentially near an axis as ε→0, so this identity asserts neither feasible angle precision nor noise-stable recovery. It applies to the full exact limiting function and does not distinguish permuted layers. The zero-λ limiting value obtained by λ↓0 is ∫sqrt(a²−m²); the theorem does not insert λ=0 into t=exp(−λ/ε), which would give t=1.

## Replay and literature boundary

Run `python3 check.py | cmp - replay.txt`. The script solves the scalar multiplier for two equally thick layers a=1 and a=4 in log variables. It checks convergence to the explicit slopes below the cutoff and checks the logarithmic decay above it with broad numerical tolerances; the proof does not depend on these floats.

The endpoint note cites the primary literature on periodic surface homogenization and the stable norm, in particular [Chambolle–Goldman–Novaga](https://arxiv.org/abs/1205.1289) on directional differentiability of the p=1 stable norm. Here the statement compares p>1 derivatives on an exponentially ε-dependent directional path. It does not assert the same formula for curved, unlayered interfaces or claim priority.
