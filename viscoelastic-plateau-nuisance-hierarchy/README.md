# Which plateau calibrations matter for finite-frequency time-moment recovery?

Author self-check. This extends [the calibrated hierarchy](../viscoelastic-time-moment-probe-hierarchy/README.md) to an uncertain baseline. Exact frequency reading locations, bounded additive complex errors, deterministic adaptive selection and a positive compact rate window; not a material-device calibration or a stochastic noise claim.

Let C(s)=C0+∫s/(s+r)dμ with nonnegative μ on known [a,b]⊂(0,∞) and no free dashpot. The modulus increment M=μ([a,b]) is bounded above and below by fixed positive constants. C0 lies in a nontrivial bounded positive interval. Target M_k=∫r^(-k)dμ. If **C0 is not supplied**, let p=floor(k/2) (rather than floor((k−1)/2) with known C0). For n≥1 complete readings the sharp error exponent for deterministic algorithms is

    2(n−p)/(2(n−p)+k)    for p<n,

and no consistent estimation is possible when p≥n, even with exact readings. Thus odd orders are unchanged, while an unknown relaxed plateau costs one interpolation degree for even orders, including M_2. The lower bound still holds if **either** a common instantaneous plateau is known (allow the increment to vary) **or** the total increment is known (both plateaux can translate together). If both are known the relaxed plateau is fixed, so use the calibrated theorem. Bounds assume the nuisance has a genuine interval of allowed variations around a positive interior model. Interpretation for high-frequency moments is symmetric by the [reciprocal transform](../viscoelastic-bidirectional-probe-pareto/README.md) and exchange of plateau roles.

## Upper

Odd k=2p+1: use loss divided by frequency and interpolate in y=ω²; the unknown constant does not enter. Even k=2p: interpolate storage itself in y, including a free constant, and extract the coefficient of y^p. In either case n nodes y_j=c_j² h² give bias O(h^(2(n−p))) from the first omitted Taylor coefficient. The noise for extracting the raw physical moment is O(ε/h^k), by scaling all nodes. Balancing proves the upper. No knowledge of C∞ or M beyond a bounded class is needed for this construction.

## Lower: broad positive spectra versus a baseline nuisance

Run the actual deterministic procedure on an exact uniform-weight interior reference over N fixed distinct positive rates. Let D(s)=product(s+r_i); N is chosen so large that N>2n+k+1 and N−2n>k. A proper real rational perturbation with this denominator has representation R(s)=R(0)+∑d_i s/(s+r_i), with d_i=−residue at −r_i divided by r_i. If R is bounded but has nonzero high limit, the same representation holds after subtracting its constant polynomial part before computing residues. Thus C0 changes by R(0), and M changes by R(∞)−R(0). All coefficients of the rational numerators constructed below are uniformly bounded; residues hence stay uniformly bounded at the fixed poles; multiply by a sufficiently small positive constant to keep both perturbed worlds passive with allowed nuisance values. The magnitude of the k-th inverse-moment gap is the absolute coefficient of s^k in R, excluding the constant. The Taylor coefficients of 1/D at even degrees are all positive.

Suppose p<n, choose h≤1 and d=2(n−p). Label the n recorded frequencies (pad after termination if needed) high if at least h. Products P of their normalized quadratic factors (s²+ω²)/(1+ω²) have coefficient sum one. If at most n−p are high, use

    R(s) = c h^d s^k P_H(s)/(P_H(0)D(s)).

It has both endpoint changes zero, target gap exactly c h^d/D(0), and sampled discrepancies at most O(h^(d+k)), zero at the high queries. Numerator control follows from P_H(0)≥2^-n h^d.

If there are more than n−p high queries, use the full product P. Freeze n−p high factors at their constants; their product is ≥2^-n h^d, so some coefficient p_j of s^(2j), j≤p, is ≥c' h^d. Use R=c s^(k−2j)P/D. It matches all complex samples exactly and its degree-k Taylor coefficient is at least c p_j/D(0) without even-coefficient cancellation. R(∞)=0, so it applies as stated when C∞ is known and total free. If the total is fixed instead, enforce R(∞)=R(0) as follows.

- An odd k already yields R(0)=0. For an even k with at least one frequency ≥1, first freeze one such factor (cost at most a constant) **and another** n−p high factors; these exist in the current branch. Only p−1 factors remain, giving j≤p−1 and R(0)=0 while still gaining the bound c' h^d.
- If all frequencies are <1 and the chosen exponent k−2j>0, again both endpoint changes are zero. Otherwise R=c P/D, and the leading coefficient P_lead is ≥2^-n. Replace it by R=c P(s)(1+B s^(N−2n))/D(s), with B=P(0)/(P_lead D(0)). This keeps every root and all Taylor coefficients through k, keeps numerator coefficients uniformly bounded, and ensures R(∞)=R(0). Thus fixed total still permits the same target gap even though the nuisance endpoints translate together.

Set h a sufficiently small constant times ε^(1/(d+k)) so both worlds realize the reference transcript, adaptive frequencies included. When p≥n, apply the exact-match case with d=0 and choose a coefficient of P among the first n+1 (their sum is one). For fixed total and even k>2n, the exponent is automatically positive. In the remaining exact threshold k=2n, either freeze one factor of frequency ≥1 and choose j≤n−1 (constant-size coefficient), or apply the same bounded endpoint correction when all frequencies <1. This supplies a fixed positive gap at every queried exact schedule even with known increment.

Run `python3 check.py | cmp - replay.txt`. Checks exact sample aliasing and the nontrivial fixed-increment endpoint correction in rational arithmetic.
