# Independent voltage noise: an adaptive lower bound and a matching two-center design

Research draft, author checked; not independently reviewed or run on experimental data.

The [worst-case error model](https://github.com/SHIN09-git/microstructure-transport-limits/tree/a0634eb7933c51b277b6072882391170a1e0b05e/electrolyte-close-centers-budget) treats bounded voltage offsets that cannot be averaged away. Here the same calibrated concentration/voltage operators have independent fresh Gaussian errors. The loss is expected uniform error in a Lipschitz constitutive function (e.g. corrected resistivity or reversible concentration coefficient). The result is an order law in an ideal measurement model, not a noise estimate for electrodes.

## Statement

Let the fixed compact interior target I be nonempty. The class has a fixed positive baseline margin, bounded magnitude and a nontrivial fixed Lipschitz bound. A reading is
```
Y=G(m+u)−G(m−u)+σ Z,   G'=g,   Z~N(0,1),
```
with known fixed σ>0, a fresh independent draw at each read even at repeated coordinates, and known exact centers and endpoints. The permissible intervals include the pair construction with centers 0 and h/2 from the linked model. For fixed large budget N, the minimax expected uniform error is
```
Θ((σ² log N / N)^(1/5)).
```
Constants and the asymptotic threshold allow fixed units, Lipschitz class and σ. The upper bound uses two predetermined centers with separation shrinking as N grows; all amplitude choices and repeats are nonadaptive. The lower holds for adaptive randomized choices from any number of centers, with N a fixed maximum rather than an expectation. For two constitutive functions available together one can apply the upper bound to each after the appropriate known rescaling; the lower already holds if the other function is known. The result does not assume concentration-noise coupling or time-dependent unknown bias.

## Upper: repeated small differences via the two centers

Choose h=(σ² log N/N)^(1/5) times a fixed units constant. Use O(1/h) equally spaced target points and read each primitive in the identity G(x+h)−G(x)=sgn(x+h/2) J_(h/2)(|x+h/2|)−sgn(x)J_0(|x|) independently r=Θ(Nh) times. Average and divide by h. Deterministic averaging bias relative to g(x) is ≤Lip(g)h/2. Pointwise standard deviation is at most Cσ/(sqrt(N) h^(3/2)); the expected maximum over O(1/h) Gaussian errors is bounded by that value times C sqrt(log(2/h)), by the union subgaussian tail bound or its exponential moment form. The displayed h balances these terms. Nearest-grid-point interpolation adds O(h). Repetitions cost actual readings; there is no claim that all steady polarization states can be held during them without experimental drift.

## Lower: a stronger endpoint oracle, independent posterior bits even under adaptive sampling

It is safe to give the algorithm a stronger oracle: allow at most 2N adaptive individual primitive measurements G(x)+N(0,σ²/2) anywhere. Two independent endpoint requests and subtraction reproduce any legal interval reading with the correct σ², so a lower bound in this larger experiment transfers. Arbitrary additive normalization can be fixed in the construction. Prove the stronger lower bound by placing M disjoint compact supports of width h≈c/M within I, and using
```
G_θ(x)=G_baseline(x)+Σ_i θ_i d h² ψ((x−x_i)/h),    θ_i∈{−1,+1}
```
with smooth bump ψ, fixed small d, and independent fair signs. All derivatives lie in the same positive Lipschitz class. A derivative landmark in each bump has a deviation ≥c₀h with sign θ_i, so uniform error smaller than c₀h would recover *all* signs.

Subtract the known baseline at the oracle and write a_r for the requested bump value, zero outside all supports; |a_r|≤μ=C h². Each request affects at most one sign. For a fixed algorithm seed, a realized adaptive path has a likelihood that factors over signs: every location is a function of preceding observations and imposes no extra likelihood factor conditional on that whole realized transcript. The posterior is therefore a product, with per-coordinate log likelihood ratio ℓ_i. For its realized Gaussian samples,
```
ℓ_i = (2θ_i/σ₀²) Σ_(r in i) a_r² + (2/σ₀) Σ_(r in i) a_r Z_r ,
σ₀²=σ²/2 .
```
Locations, coefficients, and stopping depend only on preceding observations; pad with zero-coefficient draws if necessary. The second term is a martingale under the true signs and the seed, and the sum of its expected squared values over i is at most 8N μ²/σ₀². Cauchy–Schwarz, with the explicit drift bound, gives
```
(1/M) E Σ_i |ℓ_i|
 ≤ 4N μ²/(Mσ₀²) + sqrt(8N μ²/(Mσ₀²)).
```
This argument does not assume an allocation fixed before the responses.

On a transcript, let p_i=1/(1+exp|ℓ_i|) be the smallest posterior error in deciding sign i. The maximum posterior probability of getting every bit correct is Π_i(1−p_i) ≤ exp(−Σ_i p_i), and Jensen gives Σ_i p_i≥(M/2)exp(−Σ_i|ℓ_i|/M). If N μ²/(Mσ₀²)≤c log M for small fixed c, the expectation just bounded is at most (log M)/8 for large M. With probability at least 3/4 the actual average is ≤(log M)/2 by Markov, and the posterior success on that event is ≤exp(−sqrt(M)/2). Thus any estimator misses some derivative landmark sign with probability bounded away from zero under this prior. The expected uniform error is Ω(h). Choosing M≈[(N/(σ² log N))^(1/5)] times a sufficiently large fixed constant realizes the required budget inequality; a lower bound on prior-average risk is also a lower bound on worst-case risk. This explains why sequential or content-adaptive read allocation cannot remove the maximum-error logarithm in this class, unlike some integrated losses.

## Scope and check

This is fixed nonzero noise, fresh conditional independence and exact registration. Systematic voltage offsets can instead invoke the worst-case square-root floor under additional bounds; no stochastic model for electrode or optical error is inferred. Neither normalized thermodynamic factors with an unknown transference frame nor phase-dependent potential reconstruction are asserted. Run `python3 check.py | cmp - replay.txt` for likelihood normalization, posterior product implication and exponent-scaling arithmetic. Proof above handles the adaptive path; the checker is not a simulation of a battery.
