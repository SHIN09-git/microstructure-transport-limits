# A finite positive wavelength band can still recover integrated spinodal matrices almost linearly in noise

Author-checked research draft; not independently reviewed or experimentally validated.

The [long-wave matrix result](https://github.com/SHIN09-git/microstructure-transport-limits/tree/46fafa81adb6b4f96492e6aa049a504fdbd57c8d/spinodal-long-wave-ordered-recovery) recovers integrated physical transport from coefficients at p=|q|²=0, despite time ordering. Long wavelengths may be unavailable. We show that the **raw propagator**, unlike its branch-dependent matrix logarithm, has a global entire bound that permits use of an observed interval bounded away from zero. The recovery modulus is nearly linear under the stated constitutive bounds, not a promise that a real single-duration optical scan is well conditioned.

## Exact coefficient identity without matrix log

Use the same finite window and L_p=−pB(t)−p²A(t), with uniformly bounded matrix fields and one calibrated species coordinate system for all wavelengths. Let
```
Φ(p)=I+p U₁+p² U₂+… .
U₁=−bar B,
U₂=−bar A+∫_(t>u) B(t)B(u) du dt.
```
The coefficients follow directly from the ordered series. With the same two alternative extra conditions as in the linked note:
- common known self-adjoint metric S: the S-self-adjoint part of the integral term in U₂ equals bar B²/2;
- forward and reproducible reversed schedules: the average of their two integral terms equals bar B²/2, without assuming a metric.

Hence bar A=bar B²/2−Sym_S(U₂) in the first case, or use the average forward/reverse U₂ in the second. There is no need to compute a principal logarithm at any measured p. This applies only to integrated matrices with this calibrated structure, not separately to instantaneous coefficients. No equality across detector species-coordinate drift is assumed.

## A bound from a finite positive band

Assume exact population propagators subject to deterministic sup error ε on fixed [p_min,p_max], with 0<p_min<p_max, and known common bound on ∫||A|| and ∫||B||. Then the diameter of feasible integrated matrices obeys, for small ε and L=log(1/ε),
```
||Δbar A||+||Δbar B|| ≤ C ε exp[C' L/log L].
```
The same order upper bound is obtained from O(L/log L) equally spaced wavelengths **in p** in this band (per schedule), independent of any sampling near p=0. This is an upper rate, not a matching minimax lower bound. It in particular implies uniqueness from exact data on any continuum interval with interior. Constants can be large when the window and the band are poorly scaled; the subpower factor is not to be interpreted as an error promise at moderate ε. Fully signed matrix propagation must already have been inferred at these modes.

**Proof.** The ordered integral series gives an entire matrix function in complex p and the uniform bound
```
||Φ(p)|| ≤ exp(C₁|p|+C₂|p|²).
```
For any fixed P>0, Cauchy estimates at radius R≈sqrt n bound the tail of the nth Taylor polynomial uniformly for |p|≤P by exp(−(n/2)log n+O(n)). To justify this directly, take R=sqrt[n/(4(1+C₂))]; then C₂R²≤n/4 and the coefficient series beyond n is bounded by exp(C₁R+C₂R²) times (P/R)^(n+1)/(1−P/R). Apply this to the difference of two feasible transfer functions. Their degree-n Taylor truncation P_n has exactly their first and second derivatives at p=0 for n≥2, and residual ≤ε on the fixed interval up to a fixed factor whenever n≥C L/log L.

For a continuum band the polynomial exterior sup on [0,p_max] is at most exp(O(n)) times its in-band sup, by the Chebyshev exterior bound after rescaling. A direct finite strategy with n+1 equally spaced p_j=p_min+j ℓ/n, ℓ=p_max−p_min, gives the same bound without using the continuum: each Lagrange basis denominator has magnitude (ℓ/n)^n j!(n−j)!, while its numerator on [0,p_max] has magnitude at most p_max^n. Summing yields sup≤(2e p_max/ℓ)^n max_j ||P_n(p_j)|| by n!≥(n/e)^n. Markov's polynomial derivative estimate on [0,p_max] multiplies this by at most O(n²) and O(n⁴) for first and second derivative at zero, respectively. Thus coefficient discrepancy is ≤ε exp(O(n)); either the fixed adjoint projection or the forward/reverse average and the bounded bar B² term give the stated result. Matrix-entry estimates are equivalent to matrix norms in the fixed finite dimension.

If the whole observed interval does include p=0, the continuum argument has no extrapolation factor; it gives improved coefficient upper bounds O(ε (L/log L)²) and O(ε (L/log L)^4) for bar B and bar A, respectively. These sharpen the previous local-log bound by exploiting the entire propagator. This endpoint statement does not assert obtaining mass-mode covariance when every experiment has identical true means: continuity of the transfer curves near p=0, rather than an observed p=0 covariance, suffices for the continuum sup comparison.

## Scope and check

The proof uses only deterministic feasible differences and known uniform matrix bounds. It does not claim a fast or practical stable inversion algorithm from few noisy images, robustness to uncalibrated per-mode matrix mixing, or that the measured band violates physical scalar-gradient theory if an unconstrained noisy Padé fit fails. Run `python3 check.py | cmp - replay.txt` for exact second-order propagator coefficients and exterior interpolation. No experiment or journal tier is asserted.
