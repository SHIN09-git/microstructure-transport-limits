# Matching logarithmic resolution of a radial swelling profile under bounded terminal readout error

Author-side checked theory with rational finite algebra replay; no independent review, experiment, or priority claim. This quantifies the calibrated [three-setting radial inverse](../chemoelastic-three-clamp-profile-inverse/README.md), not a generic battery diagnostic. Its restrictions include homogeneous known elastic moduli, mobility and local chemical Hessian L, prescribed radial loading, invariant electrical contacts, neutral plus two fixed known higher spring settings, and only radial profiles.

Let β range over positive radial functions with known bounds 0<b_*≤β≤B_* chosen so χ=L−C₀β² is uniformly positive, and with bounded spectral H^s norm for the radial Neumann Laplacian (s≥3/2). Suppose each shifted transfer, difference from the neutral setting, is observed with deterministic absolute error at most ε, for real positive p. Then the worst-case L² uncertainty is Θ((log(1/ε))^−s) as ε→0, if the prior contains a positive constant in the strict interior of the norm, positivity and upper bounds. The lower holds even with access to all p; the upper uses O(log(1/ε)) distinct positive frequencies. The same result holds if the uniform bound instead applies to the rescaled pΔZ_i. No random or correlated noise assertion is made.

## From readout to a scalar resolvent

Use F(p)=b(Q_pβ), Q_p=(I+(L/p)M)^−1, G(p)=⟨β,(I−Q_p)β⟩, and p ΔZ_i=λ_i F²/(1+λ_i G/L) from the preceding note. The scalar radial Neumann resolvent is positivity preserving and preserves constants, by its elliptic energy/maximum principle. Thus b_*≤F≤B_*, and 0≤G≤B_*². Two positive λ_i therefore give a uniformly Lipschitz recovery of F from these rescaled measurements for sufficiently small errors, using the intercept of λ_i/(pΔZ_i). At sampled p=O(N²), unscaled errors at most ε instead give O(N²ε) errors in F, harmless below.

Let ν_n denote radial decay rates of the neutral operator, x_n=ν_n/Λ with Λ=Lmπ²/R². Then x_0=0, n²<x_n<(n+1/2)² for n≥1, since the positive radial Neumann roots of tan z=z are in (nπ,(n+1/2)π). Normalized radial eigenfunctions have boundary values φ_n(R) bounded above and below in modulus, uniformly in n; they are normalized multiples of sin(k_n r)/r and the interval for the roots or tan z=z gives these bounds directly (their normalization is uniformly bounded above/below and |sin(k_n R)|=k_n R/sqrt(1+(k_n R)²)). Their supremum over the ball is O(n+1). Expansion reads F(Λ p)=Σ A_n p/(p+x_n), with A_n=φ_n(R)⟨β,φ_n⟩.

## Upper via rational spectral filters, without exact analytic continuation

Fix N≥4, choose S=N+1+q distinct equally spaced poles p_l in [N²,2N²], q the ceiling of A N for a sufficiently large fixed A. For each i≤floor(N/4), use

    r_i(x)=C_i ∏_{0≤j≤N,j≠i}(x−x_j) / ∏_{l=1}^S(x+p_l),

normalizing r_i(x_i)=1. Regard its first N+1 denominators as the base filter. For j≠i, |x_i−x_j|≥c|i−j|(i+j) from root separation, including one zero index. Thus the product in the normalization denominator is ≥ c^N [N!/2^N] N!: the |i−j| product is i!(N−i)!, and the (i+j) product is ≥N!. The base normalization constant is therefore ≤N² exp(CN). For x≥x_{N+1}, the base filter is bounded by N² exp(CN)/x, using |x−x_j|≤x. Each added denominator contributes (x_i+p)/(x+p)≤3/4 on this tail because x_i≤N²/4 and x≥N². Choose A large enough to bound |r_i(x)|≤N² exp(−cN)/x there.

All poles are simple and r_i=Σ_l c_il/(x+p_l). The total normalization is bounded by N² exp(CN)(C N²)^q, and the absolute numerator at −p_l by that times (C N²)^N. The residue denominator spacing product is (N²/(S−1))^(S−1)(l−1)!(S−l)! ≥ (N²)^(S−1)exp(−C′S); this follows from (l−1)!(S−l)! ≥ (S−1)!/2^(S−1) and the factorial bound. Thus each residue is ≤N² exp(C″N), where A is fixed. Estimate A_i by Σ_l c_il F(Λ p_l)/p_l. At exact measurements this equals A_i plus a tail bounded by N² exp(−cN)Σ_{n>N}|A_n|/x_n, exponentially small times a polynomial by Cauchy–Schwarz. Perturbing sample values adds at most exp(CN) ε after absorbing polynomial factors, also with raw unscaled errors. Divide by φ_i(R) and truncate above floor(N/4). The spectral H^s tail is O(N^−s). Taking N a sufficiently small fixed multiple of log(1/ε) proves the upper bound. This is a mathematical filter; coefficient amplification can be severe.

## Matching adversarial lower bound

Choose n from N through N+m with m=floor(N/8) and take a unit vector g in that modal span subject to m homogeneous moment identities Σ φ_n(R)g_n (x_n−x_N)^j=0 for j=0,…,m−1. There is a nonzero vector because there are m+1 unknown coefficients. For sufficiently large N, (x_n−x_N)/x_N≤1/2 over the band. Geometric expansion of p/(p+x_n) about x_N through order m−1 then gives, uniformly over every p>0,

    |b(Q_(Λp) g)| ≤ C sqrt(N) 2^−m p/(p+x_N).

Consider β_±=β_constant±δ N^−s g for fixed small δ. Their norms stay in the prior, and their positivity and pointwise bounds hold by ||g||∞=O(N^(3/2)) and s≥3/2. Orthogonality to the constant means that G is identical for the two, while their F difference has the above exponential bound times 2δ N^−s. Their rescaled transfer differences are thus exponentially close, as are the unscaled differences after division by Λp, because the displayed p factor cancels. The two spectra can be reconciled with the same uniformly noisy data when N is a sufficiently large multiple of log(1/ε); the L² distance is 2δ N^−s. This proves the lower bound even with unlimited noisily observed frequencies. The s<3/2 range is not claimed here.

Run python3 check.py and compare stdout with replay.txt for a rational surrogate eigenvalue sequence illustrating the filters/exact cancellations; the analytical proof uses the true radial-Neumann spectrum and not this surrogate.
