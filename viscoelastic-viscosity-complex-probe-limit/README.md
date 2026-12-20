# Storage does not improve the finite-query viscosity noise exponent

Author self-check; deterministic bounded-error normalized passive metrology model, not experimental calibration. This extends the [loss-only viscosity theorem](../viscoelastic-viscosity-loss-probe-rate/README.md) and remains distinct from exact recovery of a capped discrete spectrum.

Let μ be an arbitrary probability law on a known nondegenerate compact rate window [a,b]⊂(0,∞), with normalized transfer T_μ(s)=∫s/(s+r)dμ, known plateaux and no free dashpot. The target is relaxing viscosity F_μ=∫1/r dμ. A query returns a complete complex value T_μ(iω) up to absolute error ε, for any positive ω chosen by the procedure. For fixed n≥1, any deterministic possibly adaptive n-query method has worst-case error Ω(ε^(2n/(2n+1))), matching the loss-only upper strategy. More strongly, if all n query frequencies are bounded below by any fixed ω_min>0, there is a strictly positive lower bound even when **both channels are read exactly**, independent of the allowed upper frequency. Microscopic n-mode identifiability assumptions would change the problem.

## Simpler rational perturbation matching both channels

Fix 2n+2 distinct positive rates r_i strictly inside [a,b] and a uniform reference μ0 on these rates. Run the algorithm on the exact reference transcript. For a threshold h∈(0,1] let H be the recorded frequencies with ω≥h. In fixed normalized rate units set

    P(s)=product_(ω_j in H) (s²+ω_j²)/(1+ω_j²),
    D(s)=product_i (s+r_i),  R(s)=P(s)/D(s).

The factors have nonnegative bounded coefficients with coefficient sum one, so all coefficients of P are uniformly bounded across all possible transcripts. D has simple fixed poles. Degree P≤2n, strictly below deg D−1, hence R is the Stieltjes transform sum_i d_i/(s+r_i) of uniformly bounded signed weights d_i, with Σd_i=0 by the large-s order. A signed perturbation thus preserves normalization and the known plateaux when added to/subtracted from μ0; choose its scale small enough for nonnegative weights.

For high nodes the full transfer difference would be zero since R(iω_j)=0. For all ω≤h every high factor has magnitude at most its value P_factor(0), hence |P(iω)|≤P(0) and |R(iω)|≤P(0)/product_i r_i. Also P(0)≥(h²/(1+h²))^|H|≥2^-n h^(2n). Use μ±=μ0±(λ/2)Σ d_i δ_(r_i), with λ=c h^(2n)/P(0) and fixed sufficiently small c>0. Their viscosities differ by c h^(2n)/D(0). Their response differences from μ0 are zero at high frequencies and bounded by C h^(2n+1) at low ones because the complex transfer is sR(s). Choosing h a small constant times ε^(1/(2n+1)) makes every observation consistent with the reference transcript in each world. This proves the adaptive lower bound. It covers independent absolute error boxes on both real and imaginary parts as well, since the ambiguity already holds in a complex disk. It does not cover randomized algorithms with private query choices under a particular stochastic error model.

For the fixed hardware cutoff, include all recorded queries in P, and use λ just a positive sufficiently small constant (no h normalization). Their responses then agree exactly along the actual adaptive transcript, but the viscosity gap is ≥ c D(0)^(-1) (ω_min²/(1+ω_min²))^n. This is a uniform fixed-n information barrier, not a statement that many calibrated finite-band frequencies cannot help.

Run `python3 check.py | cmp - replay.txt`. Examples check exact pole identities and hard schedules; no instrument fit.
