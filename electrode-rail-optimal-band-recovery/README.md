# Order-sharp recovery of electrode rail depth from two bounded-band spectra

Author-checked inverse estimate, not independently reviewed or an electrochemical measurement. The [two-terminal electrode model](https://github.com/SHIN09-git/microstructure-transport-limits/blob/4ba257a0274967c7b4fcd625b8b48c90fbefe5ff/electrode-rail-depth-ambiguity/README.md) and [finite-band lower bound](https://github.com/SHIN09-git/microstructure-transport-limits/blob/45e31258ad26aeeb482fa9bd0017ea195a4f1b3a/electrode-rail-band-instability/README.md) motivate a finite recovery construction. This result quantifies identifiability within that separable depth/shunt model, not a claim of practical sensitivity.

For integer s≥2, suppose the resistance-depth profile θ on [0,1] has bounded ordinary H^s norm, without prescribed endpoint values or sine boundary conditions. The two calibrated terminal spectra can be sampled with absolute error ≤δ on a fixed ray segment q=ζω, ω∈[ω₀,2ω₀] with 0<2ω₀≤1 and ζ=1 or i (after fixing units). There is a finite design and reconstruction with worst-case L² error

    O( (log log(1/δ)/log(1/δ))^s ).

This matches the companion lower rate for deterministic uniform spectral error. The constants depend on the a priori norm, s and the available segment, and can be large. The q index, resistance coordinate and terminal conditions must be known; no device-noise or unknown-parameter claim.

## Explicit rational filters

Subtract the two spectra, their known terminal terms and the known ℓ-only series as in the first note. Up to a known constant multiplier the remaining observable is

    D(q)=∑_(j≥1) a_j /(1+q x_j),     x_j=1/(π j)²,   a_j=ℓ_j θ_j,

where ℓ_j=√2/(π j) and θ_j is the j-th orthonormal sine coefficient. The data residual has error O(δ) after subtraction. Fix N, let M=4N and choose M equally spaced q_i on the available ray segment. Define D_M(x)=∏_i(1+q_i x). For each n≤N a rational filter is

    F_n(x) = D_M(x_n)/D_M(x) × ∏_(1≤j≤M, j≠n) (x−x_j)/(x_n−x_j).

It equals δ_nj at the first M nodes, and, by partial fractions (numerator degree M−1), F_n(x)=∑_i c_ni/(1+q_i x). Therefore ∑_i c_ni D(q_i) estimates a_n with only a tail from j>M and an observational-noise term. The same M settings serve every recovered coefficient.

For 0≤x≤x_(M+1), |D_M(x)|≥1 on either permitted ray. Use |x−x_j|≤x_j and the exact identity

    ∏_(j≠n,j≤M) x_j/|x_n−x_j| = 2 n^(2M)/[(M−n)!(M+n)!].

With n≤M/4 and M!≥(M/e)^M, this is at most 2(e/4)^(2M), while |D_M(x_n)|≤exp(M/π²). Thus the resulting tail filter is O(exp(−cM)) uniformly in n≤N. The sum of |a_j| is bounded by C||θ||₂. At the i-th partial-fraction pole, cancellation of powers of q_i in numerator and denominator gives

    |c_ni| ≤ |D_M(x_n)| ∏_(j≠n)(1+|q_i|x_j)
             / [∏_(j≠n)|x_n−x_j| · ∏_(h≠i)|q_i−q_h|].

The first product of differences is bounded below by (c/M⁴)^(M−1); equal spacing bounds the other by (c/M)^(M−1). The numerator grows at most exponentially. Therefore the total noise weights are at most exp(C M log M), uniformly for the recovered block. Dividing by ℓ_n and combining coefficients, the error in the first N θ coefficients is at most C N^(3/2)[exp(−cM)+δ exp(C M log M)]. Take N a sufficiently small constant times log(1/δ)/loglog(1/δ) to make this o(N^(−s)).

## Why the ordinary Sobolev prior suffices

A direct sine truncation need not approximate a general H^s function at order N^(−s): boundary values can contribute a 1/n tail. Instead use the following conditional inequality for any f∈H^s(0,1), integer s≥2:

    ||f||₂ ≤ C_s[ (∑_{n≤N}|f_n|²)^(1/2) + N^(−s)||f||_(H^s)].

Integrate the sine coefficients by parts s times. For each parity the boundary contributions are a linear combination of n^(−1), n^(−3), … up to the last odd inverse power n^(−r) with r≤s, with coefficients given by endpoint even derivatives. The remainder is n^(−s) times a sine or cosine coefficient of f^(s), with harmless fixed factors. In the block N/2≤n≤N of each parity, the normalized functions (n/N)^(−r) have a uniformly positive finite-dimensional Gram matrix after division by block size: its limit is the Gram matrix of independent powers on [1/2,1]. It follows that each boundary coefficient times N^(−r) is bounded by C_s N^(-1/2) times the sum of the low-block ℓ² data norm and N^(−s)||f^(s)||₂. The associated tails ∑_{n>N} n^(−2r) have square roots O(N^(1/2−r)); adding the remainder tail gives the inequality. This argument does not assume zero traces at any endpoint.

Finally choose any candidate in the given H^s ball fitting the estimated low sine coefficients to the derived tolerance (the true profile is feasible; minimizing the finite coefficient discrepancy is also possible by weak compactness). Apply the inequality to its difference with the truth. This proves the rate. The estimator uses 2M individual impedance readings (two terminal configurations at every q_i); solving a full nonlinear battery model or measuring q is outside the assumptions.

Run `python3 check.py | cmp - replay.txt`. The rational demonstration uses rescaled x_j=1/j² and real q, checks exact interpolation and actual high-tail suppression, and prints the noise-weight sums. Their large values are a warning about finite signal precision, not an instrument forecast. The continuum recovery bound and the Sobolev step are analytic.
