# A complete finite-frame covariance certificate for a scalar linear stochastic mode

Author-checked mathematical materials draft; no independent review or experiment.

The [two-time spinodal method](https://github.com/SHIN09-git/microstructure-transport-limits/tree/5d0821d162a2a687ba62ddcb13c61fd722a36d0e/spinodal-passive-two-time-covariance) extracts drift and variance from population cross-covariances if a single stochastic mode and fresh independent detector errors are valid. This note tells when an entire **finite observed covariance matrix** is consistent with that model, and when the diagnostic can be certified from a finite number of independent movies. The certificate concerns covariances, not proof that a non-Gaussian physical process is Markov or that a specified inhomogeneous XPCS experiment satisfies the scalar model.

## Exact certificate

For frames i=0,…,n with n≥2, let W_i be observed same-time variances and C_(i,j)>0 the observed real cross-covariances for i>j. Positivity of all cross entries is an explicit restriction to the nonzero-signal case with positive real propagation and static phase. Seek a scalar model
```
X_(i+1)=a_i X_i+η_i,   a_i>0,
Y_i=X_i+e_i,
```
with centered independent innovations η_i (also independent of X₀), mutually independent detector errors e_i independent of all signal variables, and arbitrary nonnegative variances. A constant gain has been absorbed into X; variances are in image units. Such a model exists for the observed second moments **if and only if** all of the following hold:

1. For every i>j+1 with j≥1,
```
C_(i,j) C_(j+1,0) = C_(i,0) C_(j+1,j).
```
This tests all relevant quartets with a single earlier anchor. It is enough; no extra cross-covariance identities are required.
2. For 1≤j≤n−1 set a_j=C_(j+1,0)/C_(j,0) and V_j=C_(j+1,j)/a_j. Then V_j≤W_j for each interior frame, and V_(j+1)≥a_j² V_j for each transition between interior frames.
3. Endpoint feasibility: W₀≥C_(1,0)²/V₁ and W_n≥a_(n−1)² V_(n−1).

Necessity follows from C_(i,j)=V_j times the product of a from j to i−1. For sufficiency choose V₀ in [C_(1,0)²/V₁,W₀], a₀=C_(1,0)/V₀, and V_n in [a_(n−1)²V_(n−1),W_n]. Set each detector variance to W_j−V_j and each innovation variance to V_(j+1)−a_j²V_j, nonnegative by construction. Build independent centered Gaussian variables (or proper complex Gaussian in the complex-field case). The predicted C for j=0 telescope directly by the chosen transfer products. For j≥1 begin at C_(j+1,j) and propagate using the quotients of C_(i,0); condition 1 proves equality everywhere. Thus the tests are sufficient, and unidentifiable choices at endpoints are exactly the intervals just described. A piecewise-constant continuous Gaussian generator is also possible: set r_i=log a_i/(t_(i+1)−t_i) and choose the nonnegative forcing intensity whose filtered variance integral equals the agreed innovation variance.

For raw **intensity** data a further proper-Gaussian field assumption, or other independently justified fourth-moment relation, is necessary to map connected intensity covariance to field covariance. In the ideal proper Gaussian case use its positive square root (and apply the separately justified same-time calibration). The certificate alone is not a test of that distributional assumption.

## Robust diagnostic with independent repeated movies

Suppose at most K second moments are needed, independent replicate movies are available, and each paired-frame covariance estimator has a uniform finite variance bound. Means need not be assumed zero in the observed intensity: using two independent movie copies, the product (Y_i^(1)−Y_i^(2)) conj(Y_j^(1)−Y_j^(2))/2 has expectation C_(i,j); diagonal products similarly estimate W_i. Use disjoint replicate pairs. For any one entry, median-of-means on O(log(K/α)) blocks yields error O(sqrt(log(K/α)/N)) with probability 1−α/K for N independent movies, with the fixed variance factor (real and imaginary parts can be handled separately). A direct proof uses Chebyshev per block for a constant failure probability strictly below one half, then the binomial tail for independent blocks. Union bound certifies all entries simultaneously; no independence across wavelengths or frame entries is needed. Proper Gaussian fields with bounded variances, or intensities with bounded fourth moments under the chosen detector model, give the required product-variance bound.

When the participating cross-covariances are bounded uniformly above and positively away from zero, the finite ratios, logarithms and quartet products are locally Lipschitz in these moment errors. The data can be rejected if a necessary inequality is violated beyond those confidence margins. Merely not rejecting is not a proof of physical dynamics, and if a variance gap is within its error interval the diagnostic is inconclusive. Very long lags may destroy the needed lower cross bound and then the estimate has no useful conditioning. Independent movies or an independently justified replicate count matter: consecutive frames of one aging run are not independent replicas.

## Reproduction

Run `python3 check.py | cmp - replay.txt`. The checker builds exact covariance observations, reconstructs two distinct endpoint completions and verifies one positive-marginal example rejected by the interior innovation check. No instrument Gaussianity, number of independent runs, experimental optical model or phase-field tier is inferred from that calculator.
