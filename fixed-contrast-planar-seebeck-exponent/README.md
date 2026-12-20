# Sharp planar exponent for Seebeck reversal at fixed electrical contrast

Research note, author checked, not peer reviewed. This is the fixed-contrast counterpart of the [quadratic unrestricted-contrast example](../sharp-near-proportional-seebeck/README.md). It concerns uniformly positive scalar electrical and thermal laws on the planar torus, not anisotropic phase conductivities, three-dimensional lower tails or real thermoelectric devices.

Fix R>1 and consider 1≤σ≤R, σ≤k≤(1+h)σ, and 0≤S=τ s≤τ. For axes e that are eigenvectors of the uncoupled electrical effective tensor Σ_0, define the worst excursion below zero of the longitudinal open-circuit Seebeck coefficient. Equivalently one may enlarge the upper-bound class to the electrical-metric readout (Σ_0 e)·S_eff e/(e·Σ_0 e). For every ε>0 and each fixed R, as h↓0 its optimum obeys
```
c_(R,ε) τ h^(α_R+ε) ≤ worst excursion ≤ C_(R,ε) τ h^(α_R−ε),
α_R=2R/(R−1),
```
uniformly for 0<τ≤τ_0(R) small. In this logarithmic-exponent sense the power is sharp; no endpoint bound without ε, sharp prefactor, or finite-period count is claimed. The lower examples use four scalar isotropic phase types and can be chosen with strictly positive local S. R is a fixed upper bound, not a contrast diverging as h→0. In the zero-contrast case R=1 the appropriate behavior is instead [exponential](../finite-coupling-seebeck-exponential/README.md), outside this assertion.

## 1. Two analytic inputs for the planar upper bound

Put K=√R. For the periodic affine electrical corrector g_σ=e+∇u_σ with |e|=1, its small-field distribution has the uniform bound
```
|{ |g_σ|≤r }| ≤ C_R r^(2/(K−1)),    0<r≤1.
```
For completeness, divide σ by √R (leaving its gradients unchanged), lift the affine-periodic potential to the plane, and take the conjugate whose gradient is the spatial 90° rotation of (σ/√R)g_σ. The pair F is K-quasiregular: its rows are orthogonal with length ratio (σ/√R), and the Jacobian is (σ/√R)|g_σ|². Its affine periods have rows e and the 90° rotation of the average current, defining a well-conditioned invertible target lattice (determinant e·Σ_0 e/√R≥1/√R; entries bounded in terms of R). On the target torus F has degree one and is an orientation-preserving open discrete map, hence a homeomorphism (positive local degrees and surjectivity); its lift is a quasiconformal homeomorphism of the plane. Uniform normalization follows from setting F(0)=0 and its bounded, nondegenerate first lattice period; global quasiconformal quasisymmetry bounds both F and F^(-1) on the relevant fixed bounded sets. Apply [Astala's area distortion theorem](https://doi.org/10.1007/BF02392568) to F^(-1). For V={|g_σ|≤r} this gives |V|≤C |F(V)|^(1/K)≤C(r²|V|)^(1/K), the asserted exponent. The area formula is applicable to quasiconformal homeomorphisms.

For every fixed 2<p<2K/(K−1), a second uniform bound is
```
∥g_k−g_σ∥_p ≤ C_(R,p) h,
```
where g_k is the uncoupled thermal corrector with the same affine part. Here is the periodic use of [the sharp planar Beltrami invertibility theorem](https://annals.math.princeton.edu/wp-content/uploads/annals-v163-n1-p05.pdf), Theorem 3.2 there attributing the result to Astala–Iwaniec–Saksman. If div(a∇z)=div f on the torus with contrast at most R(1+h), normalize a by its geometric midrange, scale f accordingly, and take a stream function for a∇z−f on a fixed plane disk covering the unit cell. Then z plus i times the stream solves the inhomogeneous reduced Beltrami equation with real coefficient ν=(1−a)/(1+a), source bounded by C|f|, and |ν|≤(√(R(1+h))−1)/(√(R(1+h))+1). The energy bound for mean-zero z and the stream gradient gives local W^{1,2} norm ≤C_R∥f∥_2 after subtracting averages. Cut off the complex pair to be equal to it throughout the unit cell (real smooth cutoff supported in a larger fixed disk); the extra sources belong to L^p with controlled norm by two-dimensional W^{1,2} embedding into every finite L^p. In the cutoff equation take ν zero outside the disk. The sharp whole-plane operator inverse is bounded in this p for small h. Its L^p solution for the cutoff derivative agrees with the L² solution: the source and ν are compactly supported so the resulting ∂bar derivative vanishes outside the disk and belongs to L² as well. Thus ∥∇z∥_p≤C∥f∥_p. Apply this first with a=σ and f=−σ e, bounding ∥g_σ∥_p; then with a=k and f=(σ−k)g_σ, of order h. This proves the estimate without presuming a sharp periodic theorem beyond the whole-plane one.

## 2. From small thermal-field discrepancy to the excursion bound

Let Δ=g_k−g_σ and B={|Δ|>|g_σ|/2}. For β=2/(K−1), splitting at |g_σ|=r gives |B|≤C(r^β+(h/r)^p). Optimize r=h^(p/(p+β)) and apply Hölder:
```
∫_B |Δ|² ≤ C h^(2+β(p−2)/(p+β)) =: E_h .
```
On its complement g_σ·g_k≥|g_σ|²/2 and |g_k|≤(3/2)|g_σ|; on B both fields are bounded by a fixed multiple of |Δ|. Let λ=e·Σ_0 e∈[1,R], m=λ^(−1)∫σs|g_σ|². The finite-contrast weighted projection formula from the [proportional sign note](../proportional-transport-sign-obstruction/README.md) yields
```
λ^(−1)∫σ s g_σ·g_k ≥ m/2−C_R E_h,
λ^(−1)∫σ s² |g_k|² ≤ C_R(m+E_h).
```
Since k≥σ, coupling changes the normalized ratio by at most τ² sqrt(m) sqrt(C_R(m+E_h)). For small fixed τ_0 this absorbs at most m/4 and O(E_h), leaving a lower bound −C_R τ E_h for the actual weighted Seebeck coefficient. As p approaches its critical value from below, 2+β(p−2)/(p+β) tends to 2+2/(R−1)=α_R. This yields the desired upper bounds with ε, also for aligned ordinary longitudinal axes.

## 3. An explicit fixed-contrast lower construction

**Orthogonal target hierarchy.** Begin with a uniform target phase σ=R. At each pair of successive levels, first laminate fraction w of the previous composite with fraction 1−w of conductivity 1, normal x; next laminate fraction w of that result with fraction 1−w of conductivity R, normal y. Here w∈(0,1) is fixed, later chosen close to one, and σ=k inside this hierarchy. For the diagonal effective components x,y of the previous pair the next values are
```
x' = x/[w+(1−w)x],       x_next = w x'+(1−w)R,
y' = w y+(1−w),          y_next = y'/[w+(1−w)y'/R].
```
In the retained child the x force is multiplied by a_j=1/[w+(1−w)x] at the first level, and the y force by b_j=1/[w+(1−w)y'/R] at the second. The other two transfers are tangential and equal to one. Starting from x=y=R, the pair maps contract uniformly for fixed w,R on [1,R]: the derivatives are bounded by w² and (wR/[wR+(1−w)])² respectively. They have unique fixed points X,Y strictly in (1,R). Let a,b be the corresponding limiting a_j,b_j, so 0<a<1<b<1/w. Exponential convergence of x,y implies finite multiplicative comparisons
```
A_m=∏_(j=1)^m a_j ≍ a^m,    B_m=∏_(j=1)^m b_j ≍ b^m ,
```
by convergence of the sums of log deviations; constants depend on R,w. At the innermost target the force map is diag(A_m,B_m); the target volume in the hierarchy is w^(2m).

**Small signed steering.** To produce opposite y components, use an auxiliary type-2 composite. Take two equal-phase scalar laminates of constituents 1,R, with respective normals (1,−1)/sqrt(2) and (1,1)/sqrt(2). Then laminate these positive- and negative-tilted types in the y normal direction. For the positive tilt with low constituent a and high constituent R, its xy-to-yy tensor ratio is
```
r(a)=(R−a)²/(R²+6Ra+a²).
```
For a=1, r>0 and r'<0. Set the plus-tilt fraction to v=1/2−r'(1)h/(8r(1)). Leave electrical conductivities unchanged, but use k=1+h instead of 1 only in the plus-tilt low phase. For the pure electrical calculation the averaged constituent ratio 〈B/C〉 for this rank-two material is (2v−1)r=−r'(1)h/4>0. For the thermal calculation it is (2v−1)r+v(r(1+h)−r)=r'(1)h/4+O(h²)<0. The actual auxiliary xy block is 〈B/C〉 times the positive harmonic yy block; all its yy values are between 1 and R for h small. Next laminate equal halves of the target hierarchy and this auxiliary type, normal y. The hierarchy has diagonal tensor and therefore its entering y gradient is B_aux/(C_aux+C_hierarchy). It follows that, under mean e_x, its two load entries are (1,f_E) and (1,f_T) with f_E≥c_R h and f_T≤−c_R h, and both absolute values ≤C_R h. The constants are independent of m,w because the diagonal tensor bounds for the hierarchy are fixed.

Finally reflect in y and laminate the two copies normal to x with equal fractions. As in the earlier notes, this retains the x block, decouples the x and y axes in the laminate limit and mirrors both target forces without changing their dot product. The zero-coupling target forces are (A_m,f_E B_m) and (A_m,f_T B_m) up to this reflection. Select the smallest m with A_m/B_m≤c_R h/2. The products and their bounded factors imply m=log(1/h)/log(b/a)+O_(R,w)(1). The target dot product in each reflected copy is ≤−c h² B_m²; both squared forces are bounded by C h² B_m². The target volume is w^(2m)/2. The effective electrical longitudinal λ∈[1,R], so the normalized weighted cross integral has the same negative order h²(w² b²)^m. The finite-coupling correction from the weighted projection bound is at most C_R τ² times that same order; here we used the two **target-weighted** energies and k≥σ, not a geometry-independent error. Taking τ_0(R) small enough gives reversal at every 0<τ≤τ_0(R) with order at least
```
c_(R,w) τ h^(2 + 2 log(1/(w b))/log(b/a)).
```
A sufficiently small common positive shift of order τ times that power leaves the sign and bounds all local S within (0,τ], reducing the target coupling first to τ/2. The four phase types are the host 1 and R, the target with the same R but distinct S, and the thermally shifted low phase in the steering composite. All satisfy σ≤k≤(1+h)σ and 1≤σ≤R. For each fixed h and τ, sufficiently separated finite periods preserve the strict sign by successive uniform-positive cell convergence. In its aligned limiting architecture the statement concerns ordinary longitudinal Seebeck. If exact alignment is required of a finite approximant, use the y-reflection symmetry closure described below; independently, an arbitrarily nearby weighted readout always keeps the same strict sign along the approximate axis.

**Limit of the exponents.** As w↑1, the fixed-point recurrences give X,Y→sqrt(R): subtract X and Y respectively, divide the pair equations by 1−w and take limits, giving R−X²=0 and 1−Y²/R=0. Also `log a/(1−w)→−(sqrt(R)−1)` and `log b/(1−w)→1−1/sqrt(R)`. Therefore
```
2 + 2 log(1/(w b))/log(b/a) → 2+2/(R−1)=α_R .
```
For any ε choose fixed w sufficiently close to one, which proves the claimed lower power with ε. No limit in w is taken inside the finite h construction.

**Finite reflection.** On a centered unit cell put the chosen y-oriented precursor at the fine scales in the half where x>0, and make the other half its x reflection. Reflecting in x also flips x/y conductivity blocks, leaves the x block unchanged, and preserves the longitudinal bilinear pairing (both x-loads change sign). This implements the same final x-normal laminating step but with exact x-reflection invariance at each finite scale. Hence Σ_0 and the coupled law have exact spatial axis decoupling (mixed x/y entries are odd under reflection), and the usual longitudinal readout persists by continuity at fixed h,τ.

## Reproduction

Run `python3 check.py | cmp - replay.txt`. It numerically checks monotone target ratios and the limiting exponents at several R and w, and verifies the auxiliary signs for a selected explicit contrast using exact rational arithmetic. It does not claim endpoint-exponent equality without the ε loss, or physical significance for the very small responses and possibly high finite hierarchy.
