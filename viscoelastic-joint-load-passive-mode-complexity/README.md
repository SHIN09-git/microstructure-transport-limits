# Joint-load passive memory reduction: a sharp linear factor in load dimension

Author-checked research note; not peer reviewed. The [scalar rational reduction](../viscoelastic-static-rational-moment-compression/README.md) does not guarantee a common positive tensor law if fitted independently by load. Here a single block compression gives shared rates and positive semidefinite residues. Its rank dependence is worst-case sharp in a broad abstract passive matrix class, extending the [scalar lower bound](../viscoelastic-passive-compression-matching-complexity/README.md).

Let Σ be a real symmetric nonnegative matrix-valued spectral measure on [a,b]⊂(0,∞) for d load coordinates. Compress to the range of W=Σ([a,b]); measure error there after conjugation by W^{-1/2} (normalizing W to I). There is a common reduced positive realization with at most

    O(d (1+log(b/a))(1+log(1/η)))

rank-one modes, matching W exactly and giving uniform operator error ≤Cη in the time relaxation and for the Laplace–Carson law on Re s≥0. The intrinsic matrix mass and relaxed stiffness of the common-rate model are retained separately. No fitting of independent, potentially incompatible tensor entries is needed.

### Shifted block compression

Represent the measure by multiplication by the rate operator R in its Σ-weighted Hilbert space, and let B inject constant load vectors. Then B*B=W, and the law in the frequency domain is s B*(s+R)^{-1}B. For L positive real dyadic shifts σ spanning [a,b], take

    V = span{ B e_j, (R+σ I)^{-k}B e_j : 1≤j≤d, 1≤k≤m, all σ }.

Let R_V be the orthogonal compression to this space. Its spectrum stays in [a,b], and its diagonalization gives a positive rank-one mode per eigenvector (zero residues can be discarded). It reproduces every shifted vector power up to m: applying (R_V+σ I) to the true shifted vector of order k gives exactly the vector of order k−1, both in V. Taking inner products of powers on the two sides then matches every matrix resolvent moment of orders up to 2m at each shift, as well as W. Thus the polynomial-in-z_σ approximations in the previous scalar result apply *simultaneously* to the matrix law. For any scalar kernel error bounded by ε, integrating against a PSD matrix measure with total I has operator norm ≤ε by scalar Cauchy–Schwarz for its sesquilinear measures. This gives the uniform frequency error, and the same sector contour gives the time error. The dimension is at most d(1+mL).

For the common-rate strain model, the required Gram and compressed operator matrices are rational moments of the slower tensor measure. Products involving different shifts are reduced by partial fractions; the unshifted first-rate moment only adds poles at λ=0 and −1 after the known mapping r=r₀/(1+λ). They can therefore be formed by the preceding real static compatible solves and polarization, without executing a dynamic frequency sweep. This is an exact construction, not a claim that a naive matrix Gram computation is well conditioned.

### Rank lower bound in the abstract matrix class

Use Σ=I_d times the K continuous separated rate clusters of the scalar lower result, with each cluster uniform in z=exp(−r/r_j) on [1/4,1/2]. Count a residue of rank q as q rank-one modes. Let k_j be the total rank of candidate residues in the jth rate window. There is a nonzero vector polynomial P_j(z) of degree m=floor(k_j/d) such that for every rank-one candidate vector u in that window, uᵀ P_j(z_at_node)=0. There are d(m+1)>k_j free coefficients. Normalize P_j to L² norm one on the cluster's uniform z interval. The sum of the Euclidean norms of its monomial coefficients and its sup norm on [0,1] are bounded by C^{m+1} for an absolute C: expand in shifted normalized Legendre polynomials and use their three-term recurrence, then Cauchy–Schwarz on the vector coefficients.

Set Q_j(z)=[z(1−z)]^l P_j(z). At target rates in the cluster its matrix-weighted squared integral is at least (3/16)^{2l}/K. Candidate modes within the window are annihilated. Outside, z(1−z)≤1/64, and the candidate trace mass is at most d(1+2η) by the initial and final values of the time law. Thus candidate leakage is ≤d(1+2η)(1/64)^{2l} C^{2m+2}. Choose l an absolute constant times m+1+log(dK) so this is at most half the target lower bound. The norm error η controls the difference of these polynomial integrals by η[2^l C^{m+1}]²: expand both vector factors and use the operator error on the corresponding samples at (n+n′)/r_j. Consequently η≥c(dK)^{-p} exp(−C′(m+1)), with absolute constants. For sufficiently small inverse-polynomial η in dK this forces k_j=Ω(d log(1/η)); summing over K disjoint windows proves Ω(dK log(1/η)). This lower result can be realized as a direct sum of the scalar passive spectra; it is **not** claimed as a lower bound for every physically constrained elasticity tensor or for the rank count of arbitrary signed modal fits.

Replay: python3 check.py | cmp - replay.txt. The standard-library check verifies a simple shared-shift matrix moment and the degree-of-freedom inequality used by the lower construction.
