# Optimal sequential-laminate depth for thermoelectric sign reversal

Research note, author checked, not peer reviewed. This is an architecture-complexity statement for sequential laminates, not a lower bound on manufacturing steps or on the geometric complexity of arbitrary composites. Depth means the maximum number of ideal, scale-separated lamination nodes along a root-to-phase path (including any closing reflection laminate).

In d=2, allow isotropic scalar phase laws 1≤σ≤1+d_0, σ≤k≤(1+h)σ, and 0≤S≤τ for fixed sufficiently small τ>0. For b=d_0+h small and h>0, the minimum sequential-laminate depth that can produce a negative aligned longitudinal Seebeck response has exact order
```
(1+log(1+d_0/h))/(d_0+h).
```
The lower bound on necessary depth applies in any fixed spatial dimension, to arbitrary layer normals and arbitrary numbers of children per lamination. It also rules out a negative electrical-metric readout on an arbitrary loading at that depth. The upper bound is the planar construction in the [joint contrast theorem](../joint-near-proportional-seebeck/README.md), which can use strictly positive S in all phases and exact spatial-axis decoupling. A corollary for a separately fixed electrical contrast R>1 is the order log(1/h), matching the [fixed-contrast construction](../fixed-contrast-planar-seebeck-exponent/README.md) in its allowed class.

## 1. Each thermal force-transfer map is near its electric counterpart

Study the uncoupled electrical and thermal problems on the same hierarchy. The two homogenized tensors of every subtree obey
```
I≤Σ≤(1+d_0) I,  Σ≤K≤(1+h)Σ
```
by monotonicity and scaling of the quadratic cell formula; their difference in norm is O(h). This applies at each node by induction, including anisotropic child effective tensors.

At a lamination node with normal n, children tensors A_i and layer fractions f_i, write its imposed field g=t+v n, t tangent. In child i put a_i=n·A_i n and b_i=n·A_i t. Force continuity tangentially and flux continuity normally give the child force
```
t+ n (J−b_i)/a_i,
J = (v+∑ f_i b_i/a_i)/(∑ f_i/a_i).
```
This map T_i from parent to child is linear and invertible: tangential vectors are unchanged, and its coefficient multiplying v is positive. Near the identity its norm and inverse norm are at most 1+C b. If the child tensors and averages are replaced by their thermal counterparts, the map differs by at most C h in operator norm. Indeed all a_i stay uniformly away from zero, ∑ f_i/a_i stays in the same bounded positive range, and all sums are convex averages; the displayed rational formula is uniformly Lipschitz in the maximum tensor difference and has no dependence on the number of children or their minimum fraction. For general fixed R preassigned in place of 1+d_0, the corresponding bounds are finite constants depending on R, with the map difference still O_R(h).

## 2. Compare the full products relatively along each path

Let E_j and H_j be the electrical and thermal force-transfer products from root to depth j on a selected path, both initially I. For N_j=H_j E_j^(-1)−I,
```
N_j=T_j^T N_(j−1) (T_j^E)^(-1) + (T_j^T−T_j^E)(T_j^E)^(-1),
```
where superscripts T and E designate thermal and electrical, not transpose. This follows by multiplying the two ordered products. Thus in the small-contrast range
```
∥N_j∥ ≤ C (h/b) (exp(C b j)−1).
```
Sum the geometric recurrence `u_j≤(1+Cb)^2 u_(j−1)+Ch`; changing absolute constants yields the formula. For fixed general R the weaker estimate C_R h exp(C_R j) suffices.

If depth N≤c/b log(1+b/h) with a small enough absolute c, this relative discrepancy is ≤1/4 on **every** path: use `(1+x)^a−1≤a x` for a≤1. At fixed R the same holds whenever N≤c_R log(1/h) for small h. In each phase, for any common root loading e, the uncoupled fields therefore satisfy |g_T−g_E|≤|g_E|/4 under the hierarchical realizations. This is relative to the local field, not an estimate using a positive minimum field shared by all hierarchies.

## 3. Why the finite coupled response cannot reverse

The weighted open-circuit projection identity in the [proportional-transport note](../proportional-transport-sign-obstruction/README.md) applies to hierarchical cell energies either by iterated homogenization or by the limit of finite-period realizations. For the exact limit one may also take the Hilbert space of the sequential laminate's compatible gradients, using the same quadratic minimization. To justify the local quantities without a strong convergence assumption, at each fixed hierarchy use small independent target-only thermal perturbations to recover ∫σs²|g_T|² and ∫σs²|g_E|², and a target mixed perturbation to recover ∫σs g_E·g_T via the variational first derivative. These derivatives converge from iterated finite-scale energies thanks to uniform O(perturbation²) remainders for that fixed set of uniformly elliptic phases. This provides exactly the field integrals below. The uncoupled metric uses λ=e·Σ_0 e as in the preceding theorem (for an aligned e this is the ordinary longitudinal response).

Normalize the local thermopowers as τs(x), 0≤s(x)≤1; the aggregate contrast is denoted b above. Write m=λ^(-1)∫σs(x)|g_E|². The pathwise bound gives the uncoupled mixed readout ≥(3/4)m and λ^(-1)∥s(x)g_T∥²_σ≤(5/4)²m. Since k≥σ, exact finite coupling can reduce the normalized readout divided by τ by at most (5/4)τ²m, by the projected thermal perturbation bound and Cauchy–Schwarz. Consequently a sufficiently small supplied τ cannot yield a negative value. If the leaf local S are all strictly positive, then m>0 for every nonzero affine load, and the inequality is strict. Sufficiently fine periodic approximations to a fixed strictly positive certifying architecture preserve that positive sign by continuity; no estimate is made for poorly separated physical layers.

Thus N must be at least of the asserted scale since log(1+b/h)=log(2+d_0/h) is comparable to 1+log(1+d_0/h). The earlier constructions use O(1/h) thermal rotations when h is comparable to or larger than d_0; for h≪d_0 they use O(1/d_0) steering layers and O(log(d_0/h)/d_0) orthogonal amplifier pairs. The fixed-R variant achieves depth O_R(log(1/h)). These counts close the architecture question but do not assert optimal contrast constants or optimal rank in nonlaminated patterns.

## Replay

Run `python3 check.py | cmp - replay.txt`. It verifies the relative-product recursion exactly in a rational matrix example and tests the arithmetic comparison of the logarithmic scales; the material estimates and optimality follow from the proof and prior constructive notes.
