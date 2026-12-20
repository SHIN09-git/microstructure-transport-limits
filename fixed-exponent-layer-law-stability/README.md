# Sharp logarithmic stability of a fixed-exponent layered mixed-load readout

Research note, author checked, not peer reviewed. Companion to [exact fixed-exponent identifiability](../fixed-exponent-layer-law-uniqueness/README.md). This is a different observation model than the [exponential-angle crossover](../layered-interface-angular-crossover/README.md): the tangential affine strain is fixed at one, a small normal stress is imposed, and the scalar normal strain is read. No material experiment or universal statement about nonlinear homogenization is claimed.

Let z=1/a have an unknown probability law μ on a supplied nondegenerate compact interval [l,u]⊂(0,∞). Fix a known p>2 or a known rational p∈(1,2). There is a sufficiently small fixed s>0, depending only on p,l,u, so that the optimum worst-case error in W_1 from n≥2 point reads with arbitrary absolute error ≤δ of
```
V_μ(q)=∫ f(qz) dμ(z),   −s≤q≤s,
f = inverse of x ↦ x(1+x²)^((p−2)/2)
```
has order
```
n^(−1) + 1/log(1/δ)
```
for sufficiently small δ>0, with the second term zero at δ=0. Here q is the normalized flux, i.e. the normal cell-energy derivative divided by p, and V is the resulting affine normal strain. This follows from the mixed cell multiplier calculation in the companion. Lower bounds include deterministic adaptive locations; no randomized lower bound. The lower noise bound applies even to access to the entire noisy function. Converting back from z to a only changes constants. No uniformity as p→2 is asserted. For irrational 1<p<2, exact identifiability holds by the companion theorem, but the matching upper stability proof below does not cover all such p.

## Upper bound: finite stable moments and polynomial testing

The local inverse f is holomorphic on a disk around zero, so choose R>0 such that for every μ the readout V_μ is holomorphic and uniformly bounded for |q|≤R; use s≤R/16. The companion gives
```
[q^(2k+1)] V_μ = c_k ∫z^(2k+1)dμ,
c_k=(2k+1)^(−1) binom((2−p)(2k+1)/2,k).
```
If p>2 the absolute falling product with negative upper argument has after division by k! the lower bound c/k for k≥1, where c depends on p (use the first factor ≥(p−2)/2 and all later factors ≥ their indices). If p∈(1,2) is rational, put r equal to the reduced denominator of (2−p)/2, and use k=rj. The binomial's upper argument is then separated from each integer by at least 1/r. Among k distinct integer factors, the i'th smallest distance for i≥2 is ≥(i−1)/2≥i/4, since an interval with length less than i−1 cannot contain i integers. Thus after division by k! the binomial is bounded below in absolute value by (1/r)4^(−(k−1)). The k=0 coefficient is 1 and r=1 suffices for p>2. These bounds show |c_(rj)| is bounded from below by exp(−C(j+1)).

Use N+1 Chebyshev nodes in q/s, where N+1≤n and N can be taken proportional to min{n,log(1/δ)} for small δ (at δ=0 use N=n−1). Choose N with δ≤16^(−N). Let two probabilities fit all noisy values. Their readout difference is ≤2δ on the nodes and uniformly bounded in the complex disk. Its degree-N Taylor polynomial in q/s has at those nodes maximum ≤2δ+C16^(−N) by the uniform Taylor tail bound. Its Chebyshev coefficients are recovered by the finite cosine orthogonality at cos((j+1/2)π/(N+1)), j=0,…,N (normalize the constant coefficient separately), and have magnitude ≤2 times that maximum. The sum of absolute monomial coefficients of T_j is ≤3^j by the recurrence. Therefore each monomial coefficient of the Taylor difference in q/s has magnitude ≤C (3/16)^N.

Set ν to be the pushforward of z μ(dz) under y=z^(2r). Applying the preceding bounds to coefficient indices 2rj+1≤N, the error in moment j of ν is ≤C B^(j+1)(3/16)^N with a fixed B depending on p,l,u,s. For any 1-Lipschitz test φ(z) subtract its value at l. The corresponding test ψ(y)=φ(y^(1/(2r)))/y^(1/(2r)) is uniformly bounded and Lipschitz on the fixed compact y interval. Approximate it by a polynomial of degree K, with uniform error O(1/K) and sum of absolute power coefficients ≤C D^K for some D depending only on the interval. For clarity, map the interval affinely from cos θ and approximate the even Lipschitz function by its convolution with the normalized periodic kernel (sin(Lθ/2)/sin(θ/2))^4. The kernel has degree 2(L−1), nonnegative mass one and first absolute moment O(1/L) (its unnormalized mass is bounded below by c L³ on |θ|≤1/L, and splitting at 1/L with the bound C min(L^4,|θ|^(−4)) gives numerator O(L²)). Its cosine coefficients are bounded by the supremum norm of the input times two. The T_j recurrence after affine scaling then gives the required exponential bound on power coefficients.

Take K a sufficiently small constant fraction of N. Polynomial testing gives error O(1/K)+C D^K B^(K+1)(3/16)^N=O(1/N). By the dual test formula for W_1 this bounds the ambiguity of two fits. An estimator chooses any feasible probability: the true law ensures nonemptiness. Small N is covered by the fixed interval diameter; no optimization complexity bound is asserted.

## Lower bound from observational error

Parametrize z=z_c+d cos θ on [l,u], d=(u−l)/2, and push the laws with densities (1±(1/2)cos(kθ))/π on θ∈[0,π] forward to z. They match all z-moments of degrees <k by trigonometric orthogonality. Their readouts therefore differ by at most C16^(−k) throughout [−s,s] from the analytic Taylor tail estimate. On the other hand their upper-tail difference at z_c+d cos θ is sin(kθ)/(π k); the integral in z of its absolute value is (d/(π k))∫_0^π |sin(kθ)| sinθ dθ≥c/k. The last inequality follows by restricting to [π/4,3π/4] (adjust the finitely many small k). Choosing k proportional to log(1/δ) produces a common whole-function midpoint transcript within δ, so any point policy has worst-case error at least c/log(1/δ).

## Lower bound from exact reading count

Follow a deterministic adaptive policy against a uniform density on [l,u], and freeze its at most n resulting locations. Take 2n disjoint equal small intervals in [l,u] and a smooth nonnegative bump in each, scaled horizontally and vertically by the interval length with derivative uniformly bounded. Use a linear combination of these bumps as the difference F between two tail functions. Impose the n homogeneous linear equations requiring the induced density difference −F' to annihilate each readout function f(qz). In the coefficient cube [−1,1]^(2n), any vertex of the intersection with the nullspace has at least n saturated entries; otherwise a short nonzero perturbation supported in the unsaturated coordinates would contradict being a vertex. The two densities are the uniform base plus or minus half this signed perturbation, and remain nonnegative by choosing the original bump derivative small enough. The input-mass constraint is automatic because F vanishes at the endpoints. They both produce the base transcript at the frozen locations, hence by induction the same adaptive transcript. But ∫|F|≥c/n by disjoint support, proving the reading-count lower bound. Combine the two lower bounds using max{a,b}≥(a+b)/2.

## Replay

Run `python3 check.py | cmp - replay.txt`. The rational replay checks all selected Taylor factors in two examples and the exact moment cancellation of discrete finite-difference examples; the approximations and their optimality are proved above. The transform uses a conventional analytic Hausdorff-moment mechanism, not an instrument-specific data fit. For the distinct L²/Sobolev conditional-stability formulation of the classical moment problem, see [Gerth et al.](https://www.tu-chemnitz.de/mathematik/inverse_probleme/fulltext/GHHK2021.pdf). The upper and lower constants are for a common fixed sufficiently small stress aperture; measurements outside it, and models with unknown p or unmodeled dependence, are not covered by the minimax theorem.
