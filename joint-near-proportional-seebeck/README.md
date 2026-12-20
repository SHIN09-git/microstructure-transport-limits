# Joint weak-contrast law for Seebeck reversal near proportionality

Research note, author checked, not peer reviewed. This joins the [finite-coupling exponential result](../finite-coupling-seebeck-exponential/README.md) and the [planar fixed-contrast sharp power](../fixed-contrast-planar-seebeck-exponent/README.md) with constants uniform as both contrast parameters shrink. It concerns planar scalar periodic phases and linear transport, not viability of a hierarchy or device efficiency.

Take nonnegative local S≤τ, 1≤σ≤1+d and σ≤k≤(1+h)σ, with d≥0, h>0 and d+h small. Let `W(d,h,τ)` be the largest possible negative excursion of the longitudinal open-circuit Seebeck coefficient along an axis decoupled in the effective law (for the upper bound we admit the uncoupled electrical metric readout). There are absolute positive constants, a fixed τ_0>0, and a neighborhood of d=h=0 such that, for 0<τ≤τ_0,
```
c τ exp(−C L/(d+h)) ≤ W(d,h,τ) ≤ C τ exp(−c L/(d+h)),
L = 1+log(1+d/h).
```
The construction can have strictly positive local S in every phase. This is comparability of logarithmic scales, not equality of exponential constants. For h comparable to or greater than d, the answer has scale exp(−constant/h); when h≪d it has the stronger factor log(d/h) in the exponent. The fixed-R power result identifies a sharper exponent at fixed positive d, but its constants are not asserted uniform as d→0.

## Upper bound

If h/d is not smaller than a fixed positive constant (also if d=0), apply the [variable electrical small-contrast bound](../variable-electrical-seebeck-reversal/README.md) with total thermal contrast (1+d)(1+h)−1. Its exp(−c/(d+h)) bound suffices because L is then bounded.

If h≪d, put ρ=h/d and choose p=c_0/d≥4 with sufficiently small absolute c_0. The periodic Helmholtz estimate ∥P∥_p≤Cp and a Neumann series bound the uncoupled gradients ∥g_σ∥_p≤2 and their difference ∥g_k−g_σ∥_p≤Cρ: the difference solves the conductivity equation with forcing (σ−k)g_σ, and ∥k−1∥∞≤C d. For the electrical field, the degree-one quasiconformal conjugate in the fixed-contrast note has K=√(1+d). Use normalized planar area distortion for its inverse; the constants can be bounded for K in a fixed neighborhood of one (see [Astala's area-distortion chapter](https://www.sciencedirect.com/science/article/abs/pii/S1874570902800075), disk theorem with constant 1+O(K−1) and normalized factorization). The affine periods in our conjugate are uniformly conditioned by the same argument as in that note. We get the uniform small-field estimate
```
|{|g_σ|≤r}|≤ exp(C/d) r^(c/d),   0<r≤1.
```
Indeed from |B|≤C(r²|B|)^(1/K) obtain powers 2/(K−1) and raise the fixed multiplicative constant to O(1/d).

Write Δ=g_k−g_σ and B={|Δ|>|g_σ|/2}. Split at r=sqrt(ρ). The small-field bound and Markov give
```
|B|≤ exp(C/d) ρ^(c/d) + (C sqrt(ρ))^(c_0/d).
```
When ρ is smaller than a sufficiently small fixed threshold, constants are absorbed to give |B|≤C exp(−c log(1/ρ)/d). Hölder then gives the same form for E=∫_B |Δ|² (reduce c since p≥4). Repeat the finite-coupling comparison from the fixed-contrast paper: put m=∫σs|g_σ|²/λ, λ=e·Σ_0 e. The unperturbed mixed readout relative to τ is at least m/2−CE, and the normalized thermal target energy at most C(m+E). The exact projection error is at most Cτ² sqrt(m) sqrt(m+E), hence for small fixed τ_0 the total negative part is at most Cτ E. The bounded intermediate range of ρ is covered by the first paragraph. Together these imply the uniform upper estimate.

## Lower bound when h≪d: amplify a small, signed difference

Write R=1+d. It suffices here to take ρ=h/d below a small absolute constant, because in the other regime the previous σ=1 construction already gives τ exp(−C/h). We give a different steering stage than in the fixed-R proof: its effect is order h/d, rather than order h times a contrast-dependent prefactor. The contrast budget is spent only in thermal scaling of the high phase in the steering stage, not in a change of its electrical conductivity.

### A. The orthogonal amplifier

Inside the finest retained packet use the pair hierarchy of the fixed-R note (host 1 normal x, then host R normal y from inner to outer), with fixed retained fraction w_a>0 chosen small. Throughout the amplifier put k=σ. Each pair contracts the x force by a_j∈[1−C d,1−c d] and amplifies y by b_j∈[1+c d,1+C d]. To see the strict bounds, immediately before the normal-x step its x tensor is ≥R−C w_a d because the outermost host of the previous pair was R; for the initial target take σ=R. And after the normal-x step the y tensor is the arithmetic w_a average with 1, so is ≤1+w_a d; use the explicit a_j,b_j formulas in the fixed-R note. The total amplifier force transfer is diagonal (A_m,B_m) with A_m/B_m≤exp(−c m d), B_m≥1. Insert a single normal-x buffer with host 1 and small retained fraction w_s, so the tensor at the outer side of the amplifier is within Cw_s d of I. The buffer's diagonal exact force transfer can be included in (A_m,B_m); it only changes constants and does not contract y.

### B. A controlled steering stack

Outside this buffer, use N dilute alternating-host laminates with retained fraction w_s, alternating hosts κ_j=1,r, where r=R electrically and r=R(1+h) thermally. Start the outer-to-inner force traversal with mean e_x. The innermost effective tensor (the buffered amplifier) is fixed while varying r across [R,R(1+h)] and is within Cw_s d of the ideal host 1. Each exact steering force map T_j(r) satisfies
```
∥T_j(r)−T_j^0(r)∥≤C w_s d,
∥∂_r T_j(r)−∂_r T_j^0(r)∥≤C w_s,
T_j^0(r) = I+(κ_j/κ_(j−1)−1)n_j n_j^T.
```
Here the ideal κ_0=1 represents the buffer. For the first inequality use the layer formulas and the arithmetic/harmonic bound ∥K_j−κ_j I∥≤C w_s d. For the derivative, every effective matrix K_j(r) has ∥K'_j(r)∥≤C: phasewise monotonicity and scaling give 0≤K_j(r+u)−K_j(r)≤(u/r)K_j(r) for u≥0, and the matrices are smooth in r by the rational layer formulas. The effective rank-one formula is smooth on this fixed uniformly positive set and equals exactly κ_j I at w_s=0, independent of its previous tensor. Differentiating this formula and using bounded K' gives ∥K'_j−κ'_j I∥≤C w_s by a mean value estimate in w_s. The exact force map is likewise smooth in the local tensor, r and w_s (use the explicit normal flux formula in the weak-coupling note); this proves the claimed derivative comparison including the fixed buffer. Its constants are absolute and independent of rank and orientations.

To choose normals, pick α∈[π/12,π/4]. At r=R design an ideal outer-to-inner trajectory: at each high-ratio transfer set the normal at angle α counterclockwise from the incoming ideal direction, and at each inverse-ratio transfer take the perpendicular to that normal. Both ideal transfers act on direction identically because T_(r^(-1))(n^perp)=r^(-1)T_r(n) in 2D. The ideal per-step counterclockwise angle is
```
φ(R,α)=α−atan(tan(α)/R).
```
Use N=ceil((5π/2)/φ(R,π/4)), so N≍1/d. The total ideal turn ranges from approximately 5π/4 at α=π/12 to approximately 5π/2 at α=π/4 as d→0; this follows by differentiating φ at R=1. The exact turn at r=R differs by O(w_s) uniformly over α: each one-step angular error is O(w_s d), while incoming angles have Lipschitz amplification ≤1+C d, so sum the geometric progression over N=O(1/d) steps. Choose w_s small enough to preserve a fixed interval around 2π. The normals depend continuously on α, hence so does the exact terminal angle lifted through its small per-step increments.

We also need its sensitivity to r. For a fixed orientation schedule and any incoming angle within a small absolute neighborhood of its ideal incoming angle at r=R, the partial derivative in r of the ideal outgoing angle is in [c,C]. For the direct transfer this follows by scaling the normal component and differentiating `atan(tan(β)/r)` for β at bounded distance from 0 and π/2; the perpendicular identity above makes the inverse-ratio case identical in direction. Since ∥T_j−T^0_j∥ and ∥∂_r T_j−∂_r T^0_j∥ are small, the exact partial derivative remains in [c',C']. Its outgoing-angle derivative in the incoming angle is det(T_j)/|T_j e_θ|², between 1−C d and 1+C d because T_j=I+O(d). These facts hold along the whole r interval: the finite-rank stability recurrence first gives an O(w_s+h/d) deviation from the r=R ideal path (using the uniform upper derivative and N=O(1/d)); choose w_s,ρ sufficiently small to keep within the stipulated neighborhood. The chain rule now bounds the terminal derivative by cN and CN (sum the initial ≥c' contribution from each step with products bounded between fixed positive constants because Nd is bounded). Thus raising r from R to R(1+h) increases the terminal angle by between cρ and Cρ.

Use the continuous freedom in α to make the actual electrical terminal angle 2π−bρ for a fixed positive b smaller than half the lower constant just obtained. The thermal terminal angle is then 2π plus a positive angle comparable to ρ. Norms of both fields lie between fixed positive constants because every steering map is I+O(d) and Nd is bounded. Hence the fields entering the buffered amplifier have comparable positive x components of order one and opposite y components of size comparable to ρ. This tuning needs no differential alignment of the eventual macroscopic voltage; it is only a choice of layer orientations.

### C. Sign, magnitude and a real periodic laminate limit

Take m=ceil(C d^(-1) log(1/ρ)) amplifier pairs, with C large enough that A_m/B_m≤cρ. The exact same diagonal amplifier acts on both fields because k=σ in it. Their target dot product is ≤−c ρ² B_m² and each squared force is ≤Cρ² B_m². The target occupies volume comparable to w_s^N w_a^(2m) (include the fixed buffer factor). Use s=1 only on this target. As before, x-normal laminating of a reflected copy leaves the x block and flips off-axis terms; exact x reflection can be arranged on a centered period by using mirrored fine patterns in the two halves. For the uncoupled fields on the target the dot and square estimates persist under reflection. The effective electrical x normalization is in [1,R], and the weighted local perturbation at finite τ costs at most Cτ² times the target force product scale. For sufficiently small absolute τ retain a negative order τ · volume · ρ² B_m². Add a positive common shift smaller than half that negative margin after initially using τ/2, so all local coefficients are strictly positive and below τ. Since B_m≥1,
```
volume · ρ² ≥ exp(−C (1+log(1/ρ))/d),
```
using N=O(1/d), fixed fractions and d≤1. This proves the desired lower bound. The electrical values are exactly 1 and R; thermal values are the same except for the high steering host with k=R(1+h), so the local proportionality band is satisfied. Both constructive branches correspond to finite rank at each fixed h,d; choose rational normals by continuity where needed and take scale-separated periodic realizations. Ordinary iterated homogenization passes the strict sign at fixed h,d,τ to sufficiently fine approximants. No uniform fabrication scale is inferred.

## Replay and attribution

Run `python3 check.py | cmp - replay.txt`. The replay examines thermally amplified angle differences in a sample finite steering stack, and checks the numerical pair factors and exponent scales. These float examples do not certify the analytic uniform constants. The quantitative new point is the uniform coupling of two regimes; earlier papers cited above supply the constituent quasiconformal and homogenization tools. No experimental or priority claim.
