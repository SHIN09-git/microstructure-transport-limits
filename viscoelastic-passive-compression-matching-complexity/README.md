# Matching lower bound for passive relaxation reduction at high accuracy and wide span

Author-checked research note; not peer reviewed. This sharpens the [wide-span quantile lower bound](../viscoelastic-passive-compression-wide-span-lower/README.md). It matches the order log(rate span) × log(1/error) of the [static rational reduction](../viscoelastic-static-rational-moment-compression/README.md) in a joint regime of sufficiently high relative accuracy. The lower bound uses total uniform time error and nonnegative exponential weights; it is not a statement for arbitrary signed or oscillatory approximants.

For each K≥1 there is a probability slower-rate spectrum with rate span comparable to 4096^{K−1}, realizable up to fixed mass scaling in a scalar common-intrinsic-rate laminate closure, for which any passive exponential approximation with worst absolute error η needs

    k ≥ c K log(c₀ K^{−p}/η)

whenever the logarithm is positive (constants universal). In particular, for η≤(c₀ K^{−p})² it needs Ω(K log(1/η)) modes. A constant offset may also be fitted without invalidating the bound.

### Separated continuous test clusters

Take center rates r_j=r₀ 4096^j, 1≤j≤K. Cluster j has mass 1/K, uniform in z=e^{−r/r_j} on [1/4,1/2]. Its candidate window in rate is [r_j/64,64 r_j) (boundary assignment can be consistent); windows are disjoint. Let k_j be the number of approximation rates in window j. In the z coordinate let P_j be the monic polynomial with those k_j transformed rates as roots, with P_j=1 if no node is present. Use the polynomial filter

    p_j(z) = [z(1−z)]^m P_j(z).

The target integral of p_j² over cluster j alone is at least

    T ≥ (3/16)^{2m}/[K (2k_j+1) 256^{k_j}].

Indeed z(1−z)≥3/16 on that interval, and the minimum uniform L² norm squared of a monic polynomial of degree k on an interval of length 1/4 is (1/4)^{2k}/[(2k+1) binom(2k,k)²] by the shifted Legendre polynomial. Use binom(2k,k)≤4^k.

### Control approximate leakage using nonnegative weights

All approximate nodes inside the window are annihilated exactly. Outside it, z(1−z)≤1/64< (3/16)/8, and |P_j(z)|≤1 on [0,1] since all its roots lie there. The approximate spectrum's total mass is ≤1+2η by comparing the initial and fully relaxed endpoints, even if it has a fitted constant. Thus its integral of p_j² is ≤(1+2η)(3/16)^{2m} 64^{−m}. Take

    m=2 k_j + ceil(log_64(8K)).

For η≤1/4 this leakage is ≤T/2, using 16^{k_j}≥2k_j+1. The constant offset is irrelevant because p_j(1)=0.

Now the coefficients of p_j² give an exact signed combination of time samples at times n/r_j, since z^n=e^{−r n/r_j}. The sum of their absolute values is at most 4^{m+k_j}, by the ℓ¹ product bound and roots of magnitude ≤1. Consequently error η must satisfy η≥T/(2·4^{m+k_j}). Put d=9/1024. With the stated m, and 2k_j+1≤3^{k_j}, this implies

    η ≥ c₀ K^{−p} exp(−C k_j),
    p = 1−log(d)/log(64),   C=log(3072/d²),

for an absolute c₀>0. Sum the resulting per-window lower bounds over disjoint windows. This proves the claim and matches the order of the rational upper bound in the regime stated. It also gives a log(1/η) lower bound for a fixed single nontrivial rate interval.

### Material-model realization

For equal local relaxed modulus and two distinct positive amplitudes at one common local rate, the geometric extrinsic rate of a simple inner laminate varies monotonically through an interval as its inner fraction changes. Choose a sufficiently broad amplitude contrast so all K clusters are compactly inside that interval. Their target measure is pulled back to the directional contrast measure via the nonzero continuous positive weights from the [weighted branch formula](../viscoelastic-cross-gap-spectral-link/README.md) (the same formula in its one-gap case). Scale its mass by a small common factor and add pure-phase contributions to meet any fixed f∈(0,1), as permitted by the [exact directional budget](../viscoelastic-fixed-volume-directional-spectral-budget/README.md). Thus the normalized slower target belongs to a mathematically realizable two-phase closure. The lower bound is relative to the total slower mass, which need not be large in an actual specimen.

Replay: python3 check.py | cmp - replay.txt. The checker verifies the rational leakage and exact coefficient filters through representative k,K values.
