# Noisy word stability and randomized weighted phase probes for finite-contrast transport
Research draft, not peer reviewed. Classical background is the Bergman–Milton/Golden–Papanicolaou spectral representation for effective coefficients (e.g. [Golden and Papanicolaou, CMP 90, 473–491 (1983)](https://doi.org/10.1007/BF01216179), and [Milton, bounds incorporating three-point correlation functions](https://doi.org/10.1137/1.9781611977486.ch26)). We do not claim originality for that representation, its use of moments, or its correspondence with higher phase correlations. This note gives a constructive near-Lipschitz transport-moment stability bound for **uniform word-TV noise under a BV bound**, and finite-variance, exactly unbiased estimators of the relevant spectral moments in an ideal model that samples phase labels at selected point tuples rather than constructing the whole correlation table. Prior-art search for this specific coupling/estimator remains nonexhaustive.

## 1. Spectral moments and the observable

On the unit periodic torus T^d, let f=2χ−1 with binary phase χ and finite perimeter Per(χ). Normalize pure conductivities as 1+λ and 1−λ, |λ|<1. Multiply all final formulas by the physical arithmetic mean of the two pure coefficients if needed. Direction e is unit, P is the orthogonal L² projection onto zero-mean periodic gradients, with matrix symbol k k^T/|k|² for k≠0 and 0 at k=0, and F is multiplication by f. On the gradient space put A=PFP, v=P(fe). Then A is self-adjoint, ||A||≤1 and
    k_f(e,λ)=1+λ⟨f⟩−λ²⟨v,(I+λA)⁻¹v⟩.
This follows by minimizing the primal quadratic over e+G with G a periodic gradient: its normal equation is (I+λA)G=−λv. The spectral theorem writes the defect D_f=⟨v,(I+λA)⁻¹v⟩ as ∫g_λ(t)dμ_f(t), g_λ(t)=1/(1+λt), μ_f nonnegative on [−1,1]. Its moments m_n are ⟨fe,P(FP)^n fe⟩, and m_0≤1. Each moment has n+2 factors of f. Quantified stability and measurement of these scalars are the substantive issues here.

All probability words are ordered binary joint laws at arbitrary true shifts relative to a uniform origin. D_k is their maximal total variation distance, with the convention that a bounded signed test in [−1,1] has expectation error ≤2D_k. Taking marginal words gives D_j≤D_k for j≤k.

## 2. Smooth cutoff, dyadic cancellation and TV stability

Take a real, even smooth cutoff ψ on frequency space, equal to 1 near the origin, 0 outside a compact set, and 0≤ψ≤1. Set P_J to have symbol ψ(2⁻ᴶ k)P(k), J≥0, and let K_J be its matrix convolution kernel. It is even and real, so use the convolution variable as x+h. Each P_J is an L² contraction, and P_J→P strongly. Replacing all P by P_J in m_n gives m_{n,J}→m_n by repeated strong convergence and the uniform contraction bound. Write ΔK_0=K_0 and ΔK_j=K_j−K_{j−1} for j≥1; each kernel has zero mean entrywise.

There are constants depending only on d and the chosen cutoff with
    ∫||ΔK_j|| ≤ C,  ∫||ΔK_j(h)|| dist_T(h,0) dh ≤ C2⁻ʲ,  ∫||K_J|| ≤ C(J+1).
Indeed for j≥1, ΔK_j is the periodization at scale 2⁻ʲ of the inverse Euclidean transform of
    [ψ(ξ)−ψ(2ξ)] ξ ξ^T/|ξ|² .
This annular symbol is smooth and compactly supported away from 0, so has a Schwartz inverse transform. Poisson summation gives the periodization exactly. Its normalized first absolute moment gives the second displayed bound because periodized-distance ≤ actual unfolded distance; the finite K_0 is harmless. This avoids needing norm convergence for the untruncated singular projection.

With N=n+1 links and prefix t_ℓ=h_1+···+h_ℓ, the kernel representation of m_{n,J} is the integral over x,h_1,…,h_N of
    e^T K_J(h_1)⋯K_J(h_N)e · W_f(x;h),   W_f=∏_{ℓ=0}^N f(x+t_ℓ), t_0=0 .
For j≥1 telescope its difference from level j−1 by replacing just one link i with ΔK_j, keeping K_j on earlier sites and K_{j−1} on later sites. This identity preserves the matrix multiplication order. In each such integral subtract W_f(x;h with h_i set to 0) because this second word is independent of h_i and ∫ΔK_j=0. For each fixed h, uniformly sampled x gives
    Pr(W_f(x;h) ≠ W_f(x;h_i=0)) ≤ N Per(χ) dist_T(h_i,0).
Indeed only suffix points can differ; the periodic BV translation inequality is ‖χ(·+h)−χ‖₁≤Per(χ)dist_T(h,0), followed by the union bound. One proof of the BV translation inequality is to regularize χ with a periodic approximate identity, integrate its directional derivative along a shortest lift, bound by total variation, then pass in L¹. Thus the sum of absolute tail increments after J is at most C_n Per(χ) (J+1)^n 2⁻ᴶ. No geometric smoothness or reach of the phase boundary is assumed.

For comparing f and g whose word-TV distance D_{n+2}≤ε, each two-word signed difference in a telescoping term differs in averaged x expectation by at most 4ε, since the two offsets are fixed separately. The alternative bound is the sum of their BV short-shift terms. Integrating the j kernel therefore gives
    |[(m_{n,j}−m_{n,j−1})(f)−(m_{n,j}−m_{n,j−1})(g)]|
       ≤ C_n (j+1)^n min(ε,(Per(χ_f)+Per(χ_g)) 2⁻ʲ).
The level-0 difference is at most C_n ε. In particular ε=0 implies all these moments match exactly, without a perimeter hypothesis (also follows directly for P_J and its strong limit). For ε>0, split the series at J=ceil(log₂[(1+Per_f+Per_g)/ε]), truncating below at zero. The power sum and geometric tail give
    |m_n(f)−m_n(g)| ≤ C_n ε [1+log₊((1+Per_f+Per_g)/ε)]^{n+1}.
The deterministic statement assumes uniform all-real-shift D_k. On a lag net with spacing h, the missing off-net word law variation can be bounded by k Per·h (coordinatewise shift distance) using the same translation coupling; this adds to the measured TV, not a guarantee that a coarse grid resolves every structure. The condition Per is normalized torus perimeter in the chosen length units.

## 3. Estimate a moment with exact point labels, without any full word table

There is an explicit probability density q_j(h) on the torus such that ||ΔK_j(h)||≤C q_j(h) and E_{q_j}dist_T(h,0)≤C 2⁻ʲ, including j=0 after enlarging C. One choice is the torus reduction of 2⁻ʲ Z, where the d coordinates of Z are independent with density (3/2)(1+|z|)⁻⁴. All d absolute values can be sampled as (1−U)⁻^(1/3)−1 with independently random signs. Comparing to the Schwartz kernel with the product weight proves domination under periodization. More explicitly an upper-bound constant can be obtained from the finite L¹ norms of (1−∂_{ξ_1}²)²⋯(1−∂_{ξ_d}²)² applied entrywise to the annular symbol, together with the dimension factor and inequalities comparing (1+t_i²)^−2 to (1+|t_i|)^−4. K_0 has a finite sum and q_0 bounded away from zero. Thus constants are calibratable for a fixed cutoff; the proof does not require using the unknown material to find an importance density. For K_j use p_j=(q_0+···+q_j)/(j+1); its pointwise influence ratio ||K_j||/p_j is at most C(j+1). The periodized q_j and the finite Fourier kernel are mathematical quantities; their numerical evaluation to certified accuracy is not addressed by a label-query count.

For increment j≥1, choose i uniformly among 1,…,N; draw h_i from q_j; draw each earlier shift from p_j and each later shift from p_{j−1}, independently. Let x be independent and uniform. Query exact binary labels at the two words, linked by the same x and by h_i→0. Output
    Y_j = N [e^T K_j(h_1)⋯ΔK_j(h_i)⋯K_{j−1}(h_N)e] · (W_f−W_f^0)
          / [q_j(h_i)∏_{r<i}p_j(h_r)∏_{r>i}p_{j−1}(h_r)] .
It is unbiased for m_{n,j}−m_{n,j−1}; using the *same* origin is essential. All kernel ratios bound its prefactor by C_n(j+1)^n. Squared signed difference is at most four times the indicator of a suffix sign change, so
    E Y_j² ≤ C_n Per(χ)(j+1)^{2n} 2⁻ʲ.
For j=0 sample all h_r from q_0, one word only, and divide the full product K_0 weights by the product of densities. Then E Y_0=m_{n,0} and E Y_0²≤C_n.

Now choose j with geometric mass π_j=(1−ρ)ρ^j, ρ=2^(-1/2), and return Y_j/π_j. The sequence is absolutely summable in mean by the same variance bound, and the second moment is ∑E Y_j²/π_j≤C'_n(1+Per(χ))<∞. Hence this is an exactly unbiased finite-variance estimator of the *untruncated* moment m_n using at most 2(n+2) point labels per draw. A median of independent block means gives error τ with failure δ using O(C'_n(1+Per)τ⁻² log(1/δ)) draws if a valid numerical bound on Per and the cutoff constants is supplied. The finitely many low-order moments may instead use separate bounds or importance-sample one linear combination. No stationary ergodicity, ensemble reconstruction, claim of uniformly small runtime, instrument access, physical cell registration accuracy, or intrinsic comparative sample efficiency is implied. The unbounded level means arbitrarily close coordinates occur; independent measurement noise at near-coincident points breaks the variance cancellation. For noisy or rounded labels use a *finite* truncation with an explicit bias/noise term, not this claim of exact unbiasedness. The bound given here is for an ideal repeatable exact label oracle.

## 4. Fixed-contrast confidence interval and interpretation

For λ≠0 and polynomial degree n define
    p_n(t)=[1−T_{n+1}(t)/T_{n+1}(−1/λ)]/(1+λt),
where T is the Chebyshev polynomial. The numerator vanishes at the denominator root, so p_n is a polynomial. With c=(1+|λ|)/(1−|λ|) and q=(sqrt(c)−1)/(sqrt(c)+1),
    θ=1/|T_{n+1}(−1/λ)|=2q^(n+1)/(1+q^(2n+2))<1.
It follows pointwise that (1−θ)g_λ≤p_n≤(1+θ)g_λ. Thus just one finite weighted scalar U=∫p_n(t)dμ_f(t), computable from m_0,…,m_n, gives U/(1+θ)≤D_f≤U/(1−θ). For an estimator with confidence interval [U_−,U_+] intersect nonnegative values and replace endpoints by max(0,U_−)/(1+θ) and U_+/(1−θ). The resulting k interval uses the formula of §1 and, if needed, a separate ordinary phase-fraction confidence interval. λ=0 is homogeneous, requiring no probes. No claim is made that all positive measures with finitely many moments are physically attainable.

For two media with known D_{n+2}≤ε, insert the moment stability bound into their p_n polynomial difference. For p_n(t)=∑a_j t^j, a directly certified absolute bound in the chosen coefficient normalization is
    |k_f−k_g| ≤ 2|λ|ε + λ² [∑|a_j|·|m_j(f)−m_j(g)| + θ(m_0(f)+m_0(g))/(1−|λ|)] .
Here exact word equality permits the first two terms to vanish without BV; the analytic tail remains at a fixed finite order, fully consistent with the exact counterexamples. As c→∞, q tends to one, polynomial orders and constants grow, and even nominally low-order measurement budgets can become enormous. The theorem is not a useful sample-budget promise at contrast 10⁶, and the noisy TV bound can be numerically vacuous at high contrast. Its positive contribution is a certified route to measuring selected weighted information at moderate fixed contrast without writing down a complete n-point table. Numerical comparisons for two-phase laminates and calibration are in the companion; the general stability/variance statements are analytic.

### Exact toy replay (not an experimental claim)

The companion uses twelve one-dimensional positions, four nested mean-zero rational convolution kernels, a single balanced-or-not binary laminate sign profile, and exhaustive exact summation of each anchored two-word expectation and second moment for n=0,1,2. The terminal gradient projection in this finite test agrees with the 1D continuum sign-laminate algebra: if mean sign is b, then μ=(1−b²)δ_{−b} in the normal direction. The finite variance calculation is not a calibration of the multidimensional dyadic continuum kernels. At contrast 5/4, phase sign mean 1/2, accurate degree-zero moment to ±.1, and illustration centered at the exact mean, the theoretical finite-model interval and deliberately conservative label budget are printed by the checker. The finite calibration deliberately has a known exact reference; its worst-case planning budget can exceed exhaustive inspection of this tiny array and is not offered as a practical improvement. In 1D the conductivity simply follows volume fraction, so this example tests the mechanism, not a need for high-order data. For a real multidimensional problem both the probabilistic cost constants and higher-order relevance must be computed separately.
