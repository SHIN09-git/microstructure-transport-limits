# Keeping the oriented half-energy reduces the inverse to one derivative

Research note, author checked, not peer reviewed. At a fixed known positive length λ, consider the same registered, periodic damage-only AT2 problem as in the [two-sided scan](../single-length-pinned-crack-inverse/README.md). Here the scalar readout is the left half-line impedance z(x), normalized to equal a in a homogeneous medium; it is not the summed pinned energy. A left/right spatially resolved measurement is an added mathematical assumption, not a proposed apparatus.

Let the coefficient range over a positive bounded β-Hölder ball, 0<β≤1, containing all sufficiently small perturbations of an interior constant. Constants below can depend on λ and on the class, not on n or the noise level. For n queries and deterministic error at most δ per reading, the optimal worst-case sup and L¹ errors have order
```
n^(−β) + δ^(β/(β+1)).
```
The upper uses a nonadaptive equal grid and the lower applies also to adaptive policies (including expected loss under an external randomized seed). For independent fresh Gaussian errors of fixed standard deviation σ>0, the optimal expected errors as n→∞, allowing randomized adaptive queries, have order
```
sup: (σ² log n/n)^(β/(2β+3)),
L¹:  (σ²/n)^(β/(2β+3)).
```
The comparison exponents for the summed observable are β/(β+2) for deterministic noise and β/(2β+5) for Gaussian noise. We are comparing two idealized observation mechanisms, not the laboratory cost of isolating either one.

## 1. Exact local inverse and upper bounds

The oriented impedance satisfies λ z'=a−z²/a and m≤z≤M whenever m≤a≤M. The positive root
```
a = [λ z' + sqrt((λ z')²+4z²)]/2
```
shows uniqueness and that the inverse needs only one derivative. Uniform positivity and the ordinary differential equation give a uniform C^{1,β} bound on z. The algebraic recovery map is Lipschitz in z and z' on the relevant bounded set (indeed its partials in z and z' are bounded by 1 and λ for all real arguments away from the harmless origin). Final clipping to the a priori coefficient range cannot increase error.

On a periodic uniform grid choose a coarser grid of step comparable to r=max(n⁻¹,δ^(1/(β+1))) by retaining regularly spaced readings and merging a short last interval. On each interval use a read endpoint for z and the secant for z'. The pointwise derivative bias is O(r^β) and noise loss O(δ/r), proving both deterministic upper bounds (using the prior diameter in the coarse regime). For Gaussian readings instead choose K uniform pins, with floor(n/K) independent repeats per pin. Use the empirical means in the same endpoint/adjacent-secant estimator. In sup loss the expected maximum node error is O(σ sqrt(K log K/n)) by Gaussian tails; in L¹ the expected average error is O(σ sqrt(K/n)). The adjacent difference divided by step has respectively these same bounds multiplied by O(K), as do its average or maximum over the equal intervals. Balance with K^(-β) to get the asserted rates. Use periodic differences including the last interval and ignore unused readings.

## 2. Uniformly localized signal and exact invisible bits

Split the period into K equal cells and use the cell-reflection construction from the [finite summed scan](../optimal-finite-pinned-crack-scan/README.md). For completeness, the base coefficient has cell amplitude A=c K^(-β) times a smooth periodic shape with no reflection center. Pick the cell origin at a stationary pin of the base two-sided scan. The signed-flux transfer matrix P has determinant one and equal diagonal entries there, since z_L−z_R=(P22−P11)/P12 with P12>0 and E'=−(z_L−z_R)E/(λ a). Reversing a cell changes its transfer to J P^(-1) J, J=diag(1,−1), which equals P. Hence any pattern of independent cell reversals stays in the class, and all boundary values of z are equal across all patterns. Indeed a boundary period transfer is the same product P^K, and its growing eigenvector gives the same left impedance. The within-cell readout depends only on that cell's bit, by the Riccati initial-value equation. Thus unvisited bits are exactly invisible even for an oriented measurement. A reversal changes the coefficient in that cell by at least cA in sup norm and cA/K in L¹; shifts of the asymmetric seed have a uniform strictly positive reflection gap by continuity and compactness.

Two profiles differing in a given cell have identical z at its left endpoint and coefficient discrepancy at most C A there and inside. The Riccati right-hand side is uniformly Lipschitz in both a and z on the positive rectangle [m,M]². Integrating the local difference ODE over length K⁻¹ with common initial value, Grönwall yields
```
sup over the cell |z_+(x)−z_−(x)| ≤ C A/K.
```
No global cancellation or small-contrast linearization is used. For deterministic noise take the opposite all-cell bit patterns with K comparable to δ^(−1/(β+1)), with a sufficiently large constant: the midpoint read data fit both profiles at every location. Their two field distances are of order A. For finite n at any noise, take K=2n and independent fair bits; even a genie revealing a bit exactly on each visit leaves at least half the cells unseen. Conditional on the transcript and seed all unseen bits are still independent and fair. This gives expected L¹ loss ≥c K^(-β) by summing cells, and a sup lower of the same scale either from L¹ or from testing one unseen bit. Max of the two lower orders bounds their sum up to a factor of two.

## 3. Gaussian lower and the surviving sup logarithm

Use the same independent fair bits. With an external seed held fixed, reading a point selects its only possible informative bit, and that bit's mean gap divided by σ is at most μ=C K^(-(β+1))/σ . The adaptive likelihood product has one factor per actual visit depending only on the cell bit; design choices are prescribed by the accumulated transcript, so they add no likelihood term. The bits remain independent in the posterior. Let L_i be the posterior log odds and p_i=(1+exp|L_i|)^(-1) the minimal bit error conditional on the transcript. For a Gaussian visit each true-signed log increment has conditional mean ≤μ²/2 and centered conditional variance ≤μ². If n_i counts visits to cell i, its centered sum has second moment ≤μ² E n_i by the martingale isometry; boundary visits can simply be omitted. Therefore
```
E sum_i |L_i| ≤ n μ²/2 + μ sqrt(K n).
```
If n μ²≤c K for small c, a fixed fraction of the bits in expectation have |L_i|≤1 and hence posterior error bounded below. Decoding each bit by the nearer local coefficient in L¹ gives total expected L¹ loss ≥c K^(-β). For sup loss the best conditional probability of correctly reporting **all** bits is ∏(1−p_i)≤exp(−sum p_i). If unconditional joint success were at least 3/4, with probability at least 2/3 one would have sum p_i≤log 4. At least half the K bits then have p_i≤2 log(4)/K, requiring E sum |L_i|≥c K log K for large K. The earlier inequality contradicts this when n μ²≤c' K log K. The nearest-pattern decoder from a coefficient estimate is correct for all bits if its sup error is less than half the minimum cellwise sup separation. These tests give the asserted lower rates by taking K a large constant times the corresponding n/(σ²) or n/(σ² log n) power 1/(2β+3), as in the [two-sided adaptive argument](../gaussian-pin-scan-optimal-recovery/README.md). Repetition is only helpful under fresh noise; a fixed spatial bias is not assumed to average out.

## Replay

Run `python3 check.py | cmp - replay.txt`. It checks the exact normalized positive-root inverse (via rational, squared identities), common-transfer reversals, and balancing exponents, not a physical instrument.
