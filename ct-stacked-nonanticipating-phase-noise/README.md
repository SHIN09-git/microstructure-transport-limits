# Transport readout with conditionally bounded, nonanticipating label errors

Author-side research check. The preceding [stacked-material noisy bit result](../ct-stacked-noisy-phase-bit-minimax/README.md) assumes independent symmetric errors at a common rate, or calibrates that rate at a reference plane. This extension uses no local flip calibration: conditional on the actual preceding query/answer history and the current queried coordinate, the next answer is required only to be correct with probability at least (1+g₀)/2, for a **known** g₀>0. The oracle's conditional kernels may otherwise depend on coordinate, true phase, time and observed past. They must be nonanticipating: they cannot see unrevealed private continuation coins and specify the same response kernel at the same history and next coordinate. Persistent wrong labels with no such conditional guarantee are not covered.

In exactly the same registered graph-stack class (β≥2, prior gaps, known phase conductivities), the fixed-confidence minimax tensor error for a fixed q-bit budget is still Θ((q g₀²)^{−(β+1)/2}) when qg₀² is large. This is an ideal phase-readout theorem, not a scanner error model verified on data.

## Unbiased one-coordinate decoding without estimating any error rate

Fix the position and true label b∈{0,1}, and a nonnegative amplification index i. At that position consider prefixes of an infinite hypothetical sequence of repeated queries, with odd lengths n_{i,l} of order C(1+i)2^l/g₀² for l≥0. Let M_l be the majority at the l-th prefix. The conditional bound on error probabilities implies
```
Pr(M_l ≠ b | history before this block) ≤ exp(−c g₀² n_{i,l}).
```
For example, conditionally each wrong-answer indicator has exponential moment bounded by that of Bernoulli((1−g₀)/2); iterate this inequality and apply Chernoff. No independence is used here.

Privately choose a dyadic continuation count N with Pr(N≥l)=4^{−l} and physically make only the queries up to the chosen prefix. Output
```
Z_i = M₀ + sum_{l=1}^N 4^l (M_l−M_{l−1}).
```
The sign maps are applied after reversing the raw orientation as needed. Since an unused continuation coin is not available to the oracle, each queried prefix has the same law as the prefix of the hypothetical indefinitely continued run. Thus inverse-continuation weighting telescopes in conditional expectation, giving E[Z_i | pre-block history]=b. This argument would not hold for an oracle adapted to the secretly chosen truncation. The expectation is well-defined: the probability of M_l−M_{l−1} being nonzero is at most the sum of the two majority error probabilities, and their expected absolute contributions before and after inverse weighting are identical and summable.

The conditional L² norm of Z_i−b is bounded by
```
sqrt(Pr(M₀≠b))
 + sum_{l≥1} 2^l sqrt(Pr(M_l≠b)+Pr(M_{l−1}≠b)).
```
This follows by the L² triangle inequality and the probability 4^{−l} of including the l-th term with weight 4^l. The majority bound makes it at most C exp(−c' (1+i)), with arbitrarily large decay constant by increasing prefix lengths by a fixed factor. The expected number of queries is at most sum_l n_{i,l} 4^{−l}=O((1+i)/g₀²). Z_i need not lie in [0,1]; its bounded second moment and mean, not a bounded-value assertion, are used. A finite fixed prefix decoder could not be assumed exactly unbiased under arbitrary unknown error kernels; the random series is the essential extra step.

## Insert this decoder in the same spatial protocol

The clipped spline pilot and multilevel replication of the preceding result only use the conditional majority tail bound, so their pointwise height/gradient moment bounds and their good uniform strip event remain valid. Set w=h_L^β. At each random horizontal location and selected interface, sample the vertical offset using the preceding dyadic bands with geometrically decreasing probabilities. At a band of scale 2^i w substitute Z_i minus the known predicted step for the majority-debiased residual. Its conditional mean is the true step difference at that offset. Its second moment is bounded by a constant times the true crossing indicator plus exp(−c'i); hence after importance weights, the same sum of pilot tail and decoder-error terms gives O(w²) unconditional variance for a single residual estimate. The expected number of physical bits is O(g₀⁻²) per estimate because E(1+i) under the band probabilities is bounded.

Across successive sampled horizontal/offset blocks, conditional on the fixed pilot, the mean of the stress-weighted residual estimator is always the same exact shape derivative. Even though the noise may adapt to earlier results, these **centered** block estimates are martingale differences, so the averaged mean-square bound still sums their variances. Integrating over pilot randomness gives O(w²/m) for m blocks. Together with the preceding O(h_L^{2β−1}) shape remainder, this is O(h_L^{β+1}) for m∼4^L and β≥2. The total expected count is O(4^L/g₀²). To enforce a truly fixed budget, use a sequential counter and abort with an inconclusive output if the cap is reached; before an actual abort, couple to the uncapped algorithm with the same private draws and response kernels. Markov makes the abort probability as small a constant as needed without conditioning an estimator on successful completion. With 4^L proportional to qg₀², combine the pilot, variance, and abort bounds to get the claimed uniform success probability. The fixed independent symmetric channel with flip probability (1−g₀)/2 is a subclass, so the previous lower bound with exact porosity and adaptive queries already matches this upper bound on the enlarged class.

If no valid g₀ lower bound is supplied and the error rates can vary arbitrarily with position/history, measuring one known-phase reference location does not certify an unknown worst-site gap. The common-rate calibration in the previous result is a different assumption. Spatial misregistration and persistent classifications can violate the conditional hypothesis entirely.

## Replay

Run `python3 check.py | cmp - replay.txt` and `sha256sum -c SHA256SUMS`. Exact rational toy cases enumerate history-dependent nonsymmetric flip kernels and check that a finitely truncated inverse-survival series telescopes to the final majority mean (the infinite-prefix limit is proved above). The replay also verifies the finite geometric work factor, not a physical noise model. No priority, experimental or publication-tier claim is made.
