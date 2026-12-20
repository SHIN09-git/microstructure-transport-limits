# Sharp allocation between low- and high-frequency relaxation targets

Author self-check, deterministic bounded absolute readout error and a known compact positive rate window. This is not a device specification or an empirical conclusion. The [one-sided time-moment rates](../viscoelastic-time-moment-probe-hierarchy/README.md) permit queries anywhere; this note shows the tradeoff when the same measurement budget has to recover both a slow-time and a fast-time observable.

Let μ be a probability law on fixed [a,b]⊂(0,∞). We observe T(iω)=∫iω/(iω+r)dμ up to ε using n complete complex readings, with known normalized plateaux. Estimate the inverse-rate moment ∫r^(-k)dμ and positive rate moment ∫r^l dμ simultaneously, integers k,l≥1. The latter is the signed l-th derivative at the onset of normalized stress relaxation. Choose a fixed pivot frequency; by choice of units write it as 1. Define

    p(k)=floor((k−1)/2),
    E(k,j)=2(j−p(k))/(2(j−p(k))+k) for j>p(k),  and 0 otherwise.

**Sharp Pareto statement.** For a pair of nonnegative requested exponents (u,v), there is a deterministic possibly adaptive procedure with worst-case absolute errors O(ε^u) and O(ε^v) if and only if some nonnegative integers j_L,j_H with j_L+j_H≤n satisfy u≤E(k,j_L) and v≤E(l,j_H). In particular for viscosity and initial decay rate (k=l=1), the optimal common exponent is 2 floor(n/2)/(2 floor(n/2)+1). One complex measurement cannot consistently estimate both. A fixed factor in the number of frequencies is not the same as switching from complete readings to single loss samples if application costs differ.

## Why counting only one side is valid

Take a finite support base measure μ0 with enough fixed interior rates and run the deterministic algorithm on the exact reference transcript. Let j be the number of queries below pivot 1. For an inverse moment, refine the [low-frequency adversary](../viscoelastic-time-moment-probe-hierarchy/README.md) with h≤1: factors at ω≥1 come for free because their constant term in the normalized polynomial (s²+ω²)/(1+ω²) is at least 1/2. For p=p(k)<j, put d=2(j−p).

- If there are at most j−p queries with h≤ω<1, take P_H as the product of factors for all ω≥h. P_H(0)≥2^(-n) h^d: pivot-and-above factors cost only constants, and at most j−p intermediate factors supply an h² penalty. The same perturbation R(s)=c h^d s^(k−1) P_H(s)/(P_H(0)D(s)) matches all high queries and differs by O(h^(d+k)) in transfer at low queries. A fixed denominator D over sufficiently many distinct interior rates ensures uniformly bounded signed masses and zero sum as before.
- Otherwise, freeze the constant terms of j−p intermediate factors and all pivot-and-above factors in the product for **all** queries. This leaves only p factors: the sum of the first p+1 coefficients in s² is at least c h^d. Multiply the full product by s^(k−1−2u0), selecting one index u0≤p with a sufficiently large coefficient. As before the target Taylor coefficient of the Stieltjes transform cannot cancel, since every relevant coefficient of 1/D has even degree and positive sign. This perturbation matches the whole transcript exactly.
- If p≥j, freeze all factors at/above the pivot and leave at most p factors. The exact perturbation has a constant-size target gap, independent of readout error.

This gives a lower bound Ω(ε^E(k,j)) for the inverse moment along that reference transcript. The finite list of j makes the constants safely uniform across adaptive schedules. Exact continuation of the reference transcript in each world follows as in the one-sided proof.

For the positive rate moment, push μ forward by r↦1/r and transform measurements via the elementary identity

    T_{inv μ}(i/ω) = 1 − conjugate(T_μ(iω)).

Hence reciprocal frequencies supply the inverse-rate experiment in the transformed window, with identical complex noise amplitudes. The same base measure can be used, since its reciprocal is uniform on reciprocal interior rates; the two lower tests are allowed to use different perturbations of it, independently yielding worst-case bounds for the two target risks. Thus j_H counts original ω>1. Equality at the pivot contributes to neither low-side count (in either lower argument it supplies a constant factor); j_L+j_H≤n. To prove the Pareto claim, if no allocation supports both exponents, each possible pair of observed counts violates at least one claimed error exponent on a positive gap of powers. Finitely many allocations make this incompatible with two uniform O bounds as ε→0. Conversely coordinate the two upper procedures, one at shrinking low frequencies for inverse moments and the other at growing original frequencies for the positive moments via the reciprocal identity. No stochastic-noise or random-adaptive bounds are claimed.

Run `python3 check.py | cmp - replay.txt`. Exact rational checks cover the complex reciprocal identity and the count/exponent logic.
