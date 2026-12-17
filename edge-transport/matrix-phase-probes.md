# Matrix weighted probes for noncommuting and multiphase conductivity
Research draft, not peer reviewed. Extends [scalar weighted spectral probes](weighted-phase-probe-prediction.md) and [repeat-query noise correction](weighted-phase-probe-repeat-noise.md) to known constant SPD phase tensors and a categorical microstructure. One observed word supplies a matrix-valued measurement for **all directions**, and independent classification errors with unknown point-specific confusion can still be corrected with finite expected repeated reads, under an explicit below-half error assumption. Matrix-valued Stieltjes representations are classical (see [Milton–Putinar on matrix Stieltjes functions](https://doi.org/10.1016/j.exmath.2022.12.005), [Milton’s theory of composites](https://doi.org/10.1137/1.9781611977486) and the multiphase analytic-continuation lineage of [Golden](https://doi.org/10.1016/0022-5096(86)90007-4)). We do not claim novelty for the spectral representation or laminate formulas. The quantitative noisy word transfer, matrix shared-anchor probes and occurrence-local correction are the focus. No actual classifier or material measurement is validated.

## 1. Normalize tensor contrast, not raw component anisotropy

Let the phases be a finite partition of the unit torus with labels τ(x)∈{1,…,m} and symmetric positive definite tensors C_i. Assume their positions are not known, but their C_i and a positive definite reference A_0 are known. Put
    C_i=A_0^{1/2}(I+βB_i)A_0^{1/2},   B_i=B_i^T, ||B_i||≤1,   0<β<1 .
A readily checkable sufficient condition is (1−β)A_0≼C_i≼(1+β)A_0 for all i. For example if an SPD matrix S and κ>1 satisfy S≼C_i≼κS (linear matrix inequalities at fixed κ), select A_0=(1+κ)S/2 and β=(κ−1)/(κ+1). This tensor-relative contrast can be low even when every C_i separately has a large condition number. Noncommuting or non-Loewner-ordered tensors are allowed. If all tensors coincide the no-contrast case is immediate.

Write B(x)=B_{τ(x)}. Transform physical direction e to u=A_0^{1/2}e. Variational correctors after this transformation are in the weighted gradient space G_0={A_0^{1/2}∇φ}, closed in L². Its projection P_0 has nonzero-frequency matrix symbol
    P_0(k) = (A_0^{1/2}k)(A_0^{1/2}k)^T/(k^T A_0 k),
with P_0(0)=0. Define the operator T=P_0 B P_0 on G_0 (B denotes multiplication), and V u=P_0(Bu). As before T is a self-adjoint contraction, with positive matrix spectral measure μ given by μ(S)=V^*E_T(S)V and μ([−1,1])≼I. The normal equation on G_0 gives the normalized effective tensor
    K_0=A_0^{-1/2} K_eff A_0^{-1/2}=I+β⟨B⟩−β² D(β),
    D(β)=∫g_β(t) dμ(t),   g_β(t)=1/(1+βt).
This holds even when the phase tensors have no common principal directions. For example it follows directly by expanding the quadratic energy of u+g, whose optimal g satisfies (I+βT)g=−β Vu. The matrix spectral moments M_n=V^*T^n V depend on n+2 labels; diagonal testing alone is not assumed.

## 2. Word information and dyadic stability for matrix moments

Replace P_0 by the same smooth scalar low-pass multiplier times P_0(k). These approximants are contractions and converge strongly. The annular difference symbol is smooth, compactly supported away from zero and homogeneous zero part multiplying a smooth annulus mask, so the zero-mean periodized dyadic kernels ΔK_j again have bounded matrix-norm L¹ and first absolute moments O(2^-j), and the truncated K_j have L¹ O(j+1). All constants may depend on A_0 and the cutoff: low relative β does not remove large-condition-number effects on sampling costs.

For the cutoff moment with N=n+1 links, the exact matrix integrand is
    B_{τ(x)} K_J(h₁) B_{τ(x+h₁)} ⋯ K_J(h_N) B_{τ(x+h₁+⋯+h_N)} .
Telescoping the kernels replaces one link by ΔK_j. Since its integral is zero, subtract the same ordered expression with **only its subsequent label sites** shifted back by setting that link displacement h_i to zero, *not* changing the value of its kernel multiplier. No rearrangement of the noncommuting matrix factors is involved. Given the offsets, the probability the two label words differ is at most
    N · (1/2)∑_a Per({τ=a}) · dist_T(h_i,0).
The equality of label-disagreement probability with half the sum of indicator mismatches follows pointwise, and BV bounds each indicator's translation error. If the words agree the entire matrix product agrees. Otherwise operator norms satisfy the same product-of-kernel upper bound with a factor two (the C_i normalization gives ||B_i||≤1). Hence the moment increments have the same deterministic tail estimate as in the scalar theorem.

When comparing two specimens with the same named phase tensors and cutoff, a fixed-label-word difference bounds each scalar matrix test u^T(M_f−M_g)v with unit u,v, so total variation contributes at most twice the fixed-kernel bound times word-TV. Using the same level split gives
    ||M_n(f)−M_n(g)|| ≤ C_n ε [1+log_+((1+P_f+P_g)/ε)]^{n+1}
if all arbitrary-real-offset categorical words through n+2 have TV≤ε>0. Here P is the sum of phase perimeters. Exact word equality gives exact moment equality via each smooth cutoff and strong convergence, even without finite perimeter. No property prior other than phase tensors and spatial perimeter is used in the noisy estimate.

## 3. One set of queried points gives a full tensor measurement

Use the dyadic matrix-norm proposal and common random origin as in the scalar proof, adjusting the proposal envelope constant for A_0. The numerator in a level estimator is now the difference of the two ordered matrix products with the same kernel factors. Conditional on the same shifts, its squared Frobenius norm is bounded by dimension times four times the squared kernel norms on the event that at least one of the suffix labels changes. The same dyadic proof gives a finite second moment for every entry after randomized level selection. Symmetrize each sampled matrix (the expectation is already self-adjoint). Finite query count at most 2(n+2) actual label positions per draw holds with exact labels, irrespective of the number of tensor directions later examined. A common set of matrix draws can be reused for all entries; it is not d separate directional PDE solves.

For phase errors assume conditionally independent repeated categorical readings at each given point, with unknown classifier output distribution potentially varying by point, but
    Pr(observed label is correct at x)≥1−p₀,   known p₀<1/2 .
For each a convert a raw reading to the sign +1 exactly when it reports a; relative to the truthful sign that equals +1 exactly when τ(x)=a, the flip probability is at most p₀. Use the scalar repeated-agreement estimator with independent raw streams per indicator and occurrence to get an unbiased sign Z_a with variance≤C2^-j at level j. Then
    B̃(x)=∑_a [(1+Z_a)/2] B_a
has conditional expectation B(x), Frobenius mean-square error C_{d,m}2^-j, and uniformly bounded second moment. This needs no known off-diagonal confusion matrix, but does need the pointwise correctness margin and independent repeat readouts. Use fresh occurrence streams even when two labels have identical spatial coordinates.

With finite word length, conditional independence among factors gives unbiasedness of the ordered product of B̃ factors. For its conditional square error telescope the difference from the exact product by changing one factor at a time. Bound the Frobenius square of the sum by word length times the sum of squared norms, and each summand by one factor error squared and the product of other squared norms including the fixed kernel factors. The conditional expectation factors over each occurrence, so the matrix word's measurement contribution has squared error at most C_{d,m,n}2^-j times the squared kernel prefactor. The difference of the two estimated words has the same conditional mean as the exact difference. Its intrinsic label-suffix variation is still O(P2^-j); adding the just-bounded measurement variance and averaging over the dyadic proposal yields a level moment bound C(P+1)(j+1)^{2n}2^-j. Randomized level debiasing retains finite variance and finite expected raw read count scaling by at most m times the single-sign construction for each queried label. The theory covers neither location error nor correlated and persistent label confusion.

There is also a reason unbounded (though finite-mean) randomized repetition is not cosmetic: for a fixed unknown binary observed positivity parameter θ, any algorithm using at most a deterministic T raw bits (with internal randomization and integrable output) has expected output a polynomial in θ of degree at most T by summing over its finite input decision tree. It cannot agree with −1 on [0,p₀] and +1 on [1−p₀,1] for any p₀>0, since a polynomial constant on an interval is constant everywhere. The repeated-agreement procedure removes just this fixed-cap obstruction. Finite implementations can instead specify a bias by truncation, not call it exactly unbiased.

## 4. Calibrated Loewner intervals at fixed β

For the degree-n Chebyshev reciprocal polynomial p and relative θ in the scalar note, pointwise (1−θ)g≤p≤(1+θ)g with g(t)=(1+βt)^−1. Integrating the positive matrix measure gives
    U/(1+θ) ≼ D(β) ≼ U/(1−θ),   U=∫p dμ .
All matrices are physical after final congruence by A_0^{1/2}. If the empirical Û obeys ||Û−U||≤ε, use (Û−εI)/(1+θ) and (Û+εI)/(1−θ) for the two ends. The lower end need not be PSD; one can also use D≽0 separately, but one may not take a scalar-style matrix positive part and assume Loewner dominance. Coordinate-wise median-of-means of the symmetric matrix samples followed by a union bound at entry tolerance ε/d gives an operator-norm confidence event (row sum bound). An estimate of the phase fraction matrix ⟨B⟩ has its own error interval if not known. This pipeline produces one joint all-direction guarantee, not a claim of a universally small query budget.

## 5. Rational noncommuting laminate sanity check

Take
    A_0 = diag(100,2,10),
    C_A = [[100,1,0],[1,2,0],[0,0,10]],
    C_B = [[95,−1/2,0],[−1/2,21/10,0],[0,0,11]] .
These matrices do not commute and are not Loewner ordered. Yet (1−β)A_0≼C_i≼(1+β)A_0 holds at β=1/10. Consider equal-volume layers of phases A and B normal to integer n=(1,1,0). The matrix spectral measure is one atom: write C̄=(C_A+C_B)/2, Δ=(C_A−C_B)/2 and t₀=n^T(C̄−A_0)n/(β n^T A_0 n). Then the *physical congruence* of μ is the mass
    Z=(Δ n)(Δ n)^T/(β² n^T A_0 n)
at t₀. Indeed on fields depending only on the layer coordinate, the nonzero-frequency projection is the constant rank-one projector along A_0^{1/2}n. For the balanced sign of the layer label, V is the sign multiplied by that projector times the normalized phase-difference tensor, and T acts on that particular image as multiplication by t₀: the squared sign term is constant and the zero-frequency projection removes it. This proves the formula and gives a cheap independently computed test. The companion compares C̄−β²Z/(1+βt₀) with the exact laminate solution obtained by imposing constant normal flux in each layer, and checks the degree-two Chebyshev inequality for this matrix-valued one-atom law. This is a rational theoretical example, not evidence that arbitrary anisotropic real samples are easy to characterize.

Run python3 -B matrix_phase_probes_check.py. The general moment variance, kernel and matrix functional calculus proofs are analytic; the companion checks exact material inequalities and the noncommuting laminate algebra using fractions only.
