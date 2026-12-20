# Sharp finite-view rates for registered Winterbottom silhouettes

Analytic note, author self-check. Input is the complete top-view silhouette of each **truncated** Wulff body, not free-surface coordinates or normals. Same common coordinate system, absolute scale, origin and normalized cut height at every orientation as in the [registered silhouette inverse note](../winterbottom-topview-silhouette-inverse/README.md). Claims are not about real goniometer access, crystal kinetics, or the noise of an instrument. [Gardner, Kiderlen and Milanfar](https://arxiv.org/abs/math/0608011) study rates for individual support/brightness measurements of an unchanged convex body; here each outline is the support function of a differently truncated body, sampled as a whole planar contour.

## Result

Fix d≥2, 0≤t≤τ r with τ<1 and concentric bounds rB⊂K⊂RB. Suppose the C² Wulff support h has spherical curvature matrix ∇²h+hI with eigenvalues in [b,B], b>0. There is a *fixed finite family of rotation circles*, independent of unknown K, such that N total views yield deterministic Hausdorff reconstruction error at most C(d,r,R,b,B,τ)[N^(-2)+ε] from silhouette Hausdorff errors at most ε, for sufficiently large N. This replaces a full angular grid by scans on finitely many circles. Conversely, in a class with known centered inradius 1 and slack around the sphere in the curvature and outer-radius bounds, any N directions, even deterministic adaptive, admit two bodies with identical observed silhouettes but Hausdorff separation ≥c N^(-2). This works for every fixed t∈[0,τ], and with any fixed finite point group imposed. Adversarial noise contributes a separate lower bound c ε for small ε. Thus the rates are sharp on this prior, not on unrestricted shapes or under all possible measurement models.

## Upper bound: finite circles and a smooth dual envelope

Take a sufficiently fine **constant** ε0-net of seeds e_j on the unit sphere, ε0≤min(r/(4R),sqrt(1−τ)/2). Through each seed fix any two-dimensional subspace P_j. Its great circle will be sampled at evenly spaced angular points. For any z choose |e_j−z|≤ε0, and let m=||Proj_P z||, a=Proj_P z/m. Then m≥e_j·z>τ and |a−z|≤ε0. If p=α z is the radial boundary, let v be a unit supporting normal there; then v·z≥r/R and v·a>0. In that circle select n=(t/(mα))a ± sqrt(1−(t/(mα))²)c for unit c in P perpendicular to a, choosing the sign with nonnegative contribution to v·n. Thus β=v·n≥0 and n·z=t/α. Let S_n=P_(n perp)(K∩{n·y≥t}) be the true silhouette. For w=v−βn, |w|≤1, every cap point y obeys w·y≤h_K(v)−βt. An exterior x=(α+D)z then has n·x≥t and
```
w·P_(n perp)x − h_(S_n)(w) ≥ D(v·z−βt/α) ≥ D(r−t)/R.
```
Hence exact continuous contours on these fixed circles suffice, and uniformly accurate interpolated contours yield a controlled error.

Use the degree-one homogeneous support H_K. For any unit w perpendicular to n,
```
h_(S_n)(w)=min_(λ≥0) F(n,w,λ),
F = H_K(w+λn) − λt.
```
The cap inequality gives one direction, and the single convex inequality with strict feasibility (rB and t<r) gives equality by Lagrange duality. Alternatively, the optimality condition of the dual gives a feasible supporting point with either λ=0 or contact at height t. The optimal λ satisfies 0≤λ≤L=R/(r−t) because F at zero is ≤R and F≥(r−t)λ.

Along a circle rotate n and w by the same orthogonal plane rotation, maintaining w perpendicular to n, and parametrize by angle θ. The Hessian of H_K has a radial zero and tangent curvature bounds [b,B]/||w+λn||. Since the tangential square length of n is 1/(1+λ²),
```
∂²_λ F ≥ b(1+L²)^(-3/2)=b0>0.
```
Also |∂²_θF|≤A=B(1+L)²+R(1+L), |∂_θ∂_λF|≤M=B(1+L)+R, since the first two angular derivatives of the rotation have norm at most 1 and ||∇H_K||≤R. Subtract the two first-order variational inequalities of the constrained scalar minima at different angles; strong convexity and the cross derivative bound give |λ(θ1)−λ(θ2)|≤(M/b0)|θ1−θ2|. This includes the λ=0 transition. The neighboring-optimizer sandwich gives optimal-value derivative F_θ evaluated at λ(θ), hence uniformly Lipschitz constant at most A+M²/b0. The support function along each transported w is therefore C^1,1 even when its maximizer changes from contact to a free point.

Linear interpolation between measured neighboring views in their rotating planar frames gives support error E≤ε+(A+M²/b0) a²/8 for maximum angular interval a. A measured contour supplies the support for any planar direction, so the interpolation is valid for all w simultaneously. Retain x in RB if for every continuum circle direction with n·x≥t its projected support tests lie below the interpolated supports plus E. K is retained. The separating w above for any exterior x gives D≤2ER/(r−t); the same bound holds after closure or convex hull. With O(N) samples on a fixed number of circles, a=O(1/N), which proves the first claim. Uncertainty in t, orientations or coordinate registration is outside this bound.

## Lower bound: an invisible smooth bump

Expose the algorithm to the exact silhouettes of K0=B. They are discs of radius sqrt(1−t²), and fix its N observation directions even when the next direction depends deterministically on previous data. For any one direction n, the belt |n·u−t|≤η has sphere measure O_(d,τ)(η) for small η, by the coordinate density away from ±1 (including d=2). Take η=c/N small enough; some spherical patch of radius ℓ=c'/N lies a positive multiple of ℓ away from every critical latitude. For a finite symmetry group, add all inverse orbit directions to the belt list, and choose the patch inside a fixed small generic cell of positive measure with separated copies under the group; constants can depend on the group. Perturb the spherical support by a nonnegative smooth bump f of height aℓ² there (copy on the orbit if requested). Its gradient and spherical Hessian are O(aℓ) and O(a), respectively. For small fixed a this preserves the stated curvature/outer-radius slack. The new body contains B and still has centered inradius 1; its Hausdorff support distance from B is aℓ².

On the modified patch the boundary point p'=(1+f)u+∇f has ||p'||²≤1+C aℓ², and each observed cut sees it either strictly below height t or above t+c0ℓ, because p'−u=O(aℓ) and the old patch avoided each latitude. If visible, its projection satisfies
```
||P_(n perp)p'||²≤1+C aℓ²−(t+c0ℓ)² < 1−t²
```
by taking a fixed small enough (also for t=0). Thus all altered visible boundary lies strictly inside the old disk; unchanged boundary does not exceed it. Any maximization of linear planar support in a clipped solid admits an extreme point on the original body boundary, since an interior body point on the cutting plane has a two-sided tangent segment, d≥2. The new cap shadows cannot exceed the old disk and also contain it because the new body contains B. Equal transcripts give at least half the shape error for a deterministic choice. This is a bounded-second-derivative obstruction, not an analytic-regularity lower bound.

For the adversarial ε lower bound use a nonnegative smooth bump on a fixed patch, size proportional to ε. The bounded dual formula implies that shadow support distance is at most sqrt(1+L²) times body support distance, uniformly in all directions. Midpoint silhouettes in Minkowski support coordinates are legitimate compact convex sets within ε of either possible true shadow, even when directions are chosen after previous responses. Thus deterministic contour error ε cannot generally be beaten in this model.

## Replay

Run `python3 check.py | cmp - replay.txt`. This checks an O(mesh²) envelope on synthetic transported-angle ellipsoid contours and a rational strict margin for the bump calculation. The rigorous uniform and minimax rates are the proof above, not claims inferred from a sample grid.
