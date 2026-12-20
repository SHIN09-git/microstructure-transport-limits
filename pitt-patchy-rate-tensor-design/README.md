# Robin PITT: patchy interface rates bias scalar calibration, six face normals identify a tensor

Analytic note, author self-check. This extends the [uniform-rate boundary-tube calibration](../pitt-shape-independent-robin-calibration/README.md). The experiment is an idealized uniform reservoir concentration step, homogeneous positive-definite diffusion tensor inside a smooth particle or specimen, and a bounded nonnegative local Robin velocity k(x) on its boundary. Zero k is allowed on sealed patches. There is no pore transport, unknown electrical series response, changing chemistry or measured sample here. The goal is to make explicit what the first two short-time coefficients measure when accessibility or anisotropy matters.

## Leading boundary formula including discontinuous coating

Let V be volume, A be full geometric boundary area, n exterior normal, and M the constant symmetric positive-definite diffusion tensor. For the scaled concentration Laplace transform F on the physical domain,
```
−div(M∇F)+s F=0,       n·M∇F+k F=k.
```
Writing W(z)=s times the normalized total-current Laplace transform, z=√s>0, one has
```
W(z)=B0−B1/z+o(1/z);
B0=(1/V) ∫ k dA,    B1=(1/V) ∫ k² / sqrt(n^T M n) dA .
```
This is valid for L∞ k (including patch edges), not just a smooth uniform coating.

**Proof.** Change x=M^(1/2)y, which turns interior diffusion into the Euclidean Laplacian. Unit normals transform so n_x·M∇_x=√(n_x^T M n_x) ∂_(n_y), hence the new Robin coefficient is α(y)=k(x)/√(n_x^T M n_x). The smooth domain stays a smooth compact boundary with a fixed inner tube and bounded area Jacobian. On that domain let U_z solve (−Δ+z²)U=0, ∂_n U+α U=α. For smooth α≥0, the boundary layer χ(d)α(p)e^(−z d)/(z+α(p)) has the exact outer Robin value, interior residual bounded uniformly, and yields z Tr(U_z)→α uniformly by comparison with constants O(z^−2); tangential derivatives act on a smooth projection and cutoff supported in the tube. The residual estimate follows from ∂_d² cancellation, bounded Δd times first derivative and tangential terms O(1/z) near the surface.

For bounded measurable α≥0 approximate in L² of the boundary by smooth nonnegative uniformly bounded α_j. If F_j is its solution, the difference has Robin right-hand side (α−α_j)(1−Tr F_j), with 0≤F_j≤1. On every one-dimensional normal segment of length w the exact minimum of ∫(|∂_d f|²+z²|f|²) at fixed outer trace equals z tanh(zw)|f(0)|²; the tube Jacobian is bounded below. Thus the full energy controls c z||Tr f||₂² for z≥1/w. Applied to the difference, with the nonnegative α boundary term, gives z||Tr(U_z−F_j)||₂≤C||α−α_j||₂. Let z→∞ then j→∞: z Tr U_z→α strongly in L² of the boundary. Transform back and use W=k integral of (1−F) per volume, which proves both leading coefficients. This argument handles measurable patchiness but gives no uniform rate of the remainder for arbitrary L∞ coatings.

## Scalar case: exact patchiness bias and a sharp identified interval

For M=D I and g=A/V, let m=E_A k and m2=E_A k² under normalized geometric surface area. Treating all geometric area as uniformly active in the constant-rate formula would give
```
D_naive = [B0²/(g B1)]²
        = D (m²/m2)²
        = D / [1 + CV_A(k)²]² .
```
It always underestimates true scalar D (when m>0), with equality only for a constant k almost everywhere. If the actually active fraction is p, and k is a nonzero constant on that part but zero elsewhere, the apparent diffusivity is p²D, not pD. This is the bias of the stated two-coefficient query, not a universal bias direction of every circuit or time-domain fit.

If 0≤k_-≤k≤k_+ are independently known, then m=B0/g and m²≤m2≤(k_-+k_+)m−k_- k_+. Hence, for a feasible m>0,
```
D_naive ≤ D ≤ [g ((k_-+k_+)m−k_- k_+) / B1]² .
```
This interval is sharp for these **two coefficients alone**: the constant distribution at m and the two-endpoint coating distribution of the same mean attain the second-moment endpoints, and mixing their marginal distributions attains intermediates. Measurable coating subsets of any required areas exist on a smooth boundary; this ideal sharpness does not claim a manufactured two-rate coating. If k_+=∞ without an independent second-moment bound, no finite upper D follows from the two coefficients. Using the measured mean gives a tighter endpoint than the mean-free Kantorovich bound (positive k_->0), so no assumption of an unknown “typical area” is needed.

## Tensor design: six face directions, with an optimal conditioning choice

For a specimen having two exposed planar patches with opposite normals ±n and **constant positive k over those patches**, other surfaces sealed, denote exposed area per volume g_n. The formula yields k=B0/g_n and n^T M n=[B0²/(g_n B1)]². Smooth side rounding is allowed if it is sealed; the L∞ proof includes the boundaries of the active planar patches. With specimens of the same tensor in known crystal coordinates, observations q_n=n^T M n identify M iff the matrices nn^T span the six-dimensional symmetric tensor space in 3D. Fewer than six cannot identify an arbitrary SPD M: any nonzero matrix in the nullspace perturbs an interior SPD tensor without changing any directional measurements. For example choose the axes and the three pair-diagonals. Spheres with uniform k and otherwise identical all-angle normals do not yield new independent directional information merely by rotating the specimen.

For equally precise *converted directional scalars* q_n, use Frobenius norm on symmetric tensors. Among designs with six directions, the best possible matrix condition number is sqrt(5/2), attained by six icosahedral axes. For any design the operator normal matrix has trace 6 and Rayleigh quotient 2 on I/sqrt(3), since every unit rank-one row has squared Frobenius norm 1 and dot I/sqrt(3)=1/sqrt(3). Therefore its largest eigenvalue is ≥2 and the smallest ≤4/5. The six unoriented axes through opposite icosahedron vertices have paired squared dot products 1/5, giving row Gram diagonal 1, off-diagonal 1/5, eigenvalues 2 and 4/5 (fivefold). The exact conditioning claim concerns errors after conversion from B0,B1 and g_n; nonlinear ratio error and direction/area calibration are additional. It does not assume many candidate cuts can be realized on the same material experimentally.

## Replay

`python3 check.py | cmp - replay.txt` verifies exact two-rate bias/endpoint arithmetic and the rank-one row inner products for the six icosahedral axes, with a separate tensor reconstruction check. All numbers are synthetic.
