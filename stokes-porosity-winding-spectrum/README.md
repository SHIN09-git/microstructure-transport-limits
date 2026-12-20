# Porosity-dependent sharp spectral limits for no-slip permeability

Author-checked research note, not peer reviewed or experimentally validated. The pore is a smooth open subset of the unit 3-torus, its two-sided interface reach is at least ρ, its volume fraction is φ, and its period winding has rank three. With descending eigenvalues k₁≥k₂≥k₃ of the unit-viscosity Stokes permeability tensor,

    k₁ ≥ c ρ⁶/φ,
    k₂ ≥ c ρ⁸/φ²,
    k₃ ≥ c ρ¹⁴/φ⁵,
    det K ≥ c ρ¹⁸/φ³.

Every diagonal in the period coordinates is ≥cρ⁶/φ. A necessary geometric condition is φ≥cρ². All orders are sharp in their respective classes over the dilute two-parameter range: for sufficiently small ρ and Aρ²≤φ≤φ₀, where A is an absolute large constant and φ₀ is an absolute small constant, one can keep both phases connected and carrying all primitive period windings, with exactly the specified φ and reach ≥ρ. Three families give the following full eigenvalue orders:

| Family | k₁ | k₂ | k₃ |
|---|---|---|---|
| tetrahedrally symmetric | ρ⁶/φ | ρ⁶/φ | ρ⁶/φ |
| near-collinear integer windings | φρ² | ρ⁸/φ² | ρ⁸/φ² |
| near-coplanar integer windings | φρ² | φρ² | ρ¹⁴/φ⁵ |

This is an ideal porous-flow result, not a universal upper bound on K, not a simultaneous equality in all the floors, and not an assertion about fixed material manufacturing tolerances. The fixed-φ special cases and their constructions appear in the [earlier coordinate/extreme-spectrum note](https://github.com/SHIN09-git/microstructure-transport-limits/blob/aafb5105aa057e1f54cd0558a6443b1dd44d0e8d/stokes-reach-winding-spectral-sharpness/README.md). Here the key additions are the quantified small-φ range, concentration of the test-field norm on the pore, and the uniform shortening of the long winding carriers.

## 1. Local counting and the matrix lower bound

Repeat the reach-grid construction for mesh a comparable to a fixed small multiple of ρ, keeping every grid cycle in distance ≥ρ/4 from the interface. Each vertex of a simple cycle carries a disjoint a/4-radius ball contained in the pore. Consequently each chosen cycle has at most Cφa^-3 vertices and length at most Cφa^-2. Roundings preserve winding, and simple-cycle decomposition furnishes three windings w_j spanning R³. Nonzero winding forces some cycle's length ≥1, proving φ≥cρ².

At each point the local length within radius a is at most C a, so the gradient of the mollified current is at most C a^-3 as before. This time use its *support in the pore* to conclude E_j≤Cφa^-6. With W=[w_1,w_2,w_3], the three separate Stokes test fields give

    K ⪰ c (ρ⁶/φ) W Wᵀ,     |W| ≤ C φ/ρ²,     |det W| ≥ 1.

Integer coordinate projections give coordinate floors. For s₁≥s₂≥s₃ the singular values of W, use s₂²≥1/s₁ and s₃≥1/s₁², and take the determinant of the matrix bound. This proves all displayed inequalities without an auxiliary assumption of disjoint flux witnesses.

## 2. Tube-network checklist

We first use a nominal tube scale h and length cutoff N, with fixed constants N₀≤N≤c h^-2. Later h is a fixed sufficiently large multiple of the requested lower reach bound, and N is chosen comparable to φ/h². A finite set of isolated loops, each length between cN and CN, is joined with a tree at exactly one collar per loop. The radius r is varied over a fixed interval of positive small multiples of h. All nonlocal separation at least ch and all local collar/turn geometry bounded after scaling give reach ≥c₁h for the entire r interval. The pore and solid are connected as in the linked note, and if loop windings generate Z³, both phases have the full winding property.

For each loop, the mean contribution is F_j n_j by Stokes incompressibility integrated against affine lift coordinates; a bridge of the tree has no net flux. The whole rate tensor is comparable in Loewner order to

    (h⁴/N) ∑ n_j n_jᵀ.

The upper bound is forced by each loop's order-N isolated length and the disk slice torsion lower bound for its unit flux, with uniformly equivalent tube charts. For the lower bound take a unit-flux narrow model tube entirely inside the loop pore. In a smooth normal tube chart based on a relatively parallel normal frame (or on overlapping rotated frames with rotationally invariant radial profile), push forward a parabolic axial field by the volume-flux-preserving transform. The tube metric has axial factor 1−κ(x)·y uniformly away from zero. The needed energy bound O(Nh^-4) holds: loop arclength parametrization has |κ|≤C/h, |∂_sκ|≤C/h², with scale-h collar patterns, and the vector gradient is O(h^-3), including the tangent derivative. The radial profile matches across normal frame rotations, and the field extends by zero. Alternatively fixed straight tubes in §3 first construction need no metric correction. Use max ≥ mean of the separate variational estimates even if auxiliary tests need not be disjoint.

The precise volume depends continuously on r and equals πr²∑ℓ_j+O(r² L_tree+r³), where ℓ_j are loop lengths, and L_tree is total connector length. For the long fixed-macro constructions the tree length is O(1); the near-collinear local tree is O(h). This follows by integrating the normal-tube Jacobian, whose curvature-linear part cancels over each circular disk; only a fixed number of joining charts with volume O(h³) remain, uniformly for r~h. Equivalently the volume for fixed templates is πr²∑ℓ_j+O(h²+h³), bounding connector contribution separately. This controls both the whole family and the exact target choice below.

## 3. Carrier designs up to length N

For the near-collinear example, use powers B^m of the plastic-number companion matrix from the [middle-eigenvalue construction](https://github.com/SHIN09-git/microstructure-transport-limits/blob/ad05dd7137122f3d4879989ccb471e6cd94a5c4d/stokes-pisot-middle-eigenvalue/README.md). Its positive real eigenvalue λ has complex stable pair of modulus λ^-1/2. Choose λ^m comparable to N, then all three geodesic lengths are comparable to N, the other two singular directions scale N^-1/2, and the closest nonlocal lifted copies are separated by cN^-1/2≥c'h. To join the same marked portions using an order-h local tree rather than an order-N^-1/2 tree, before applying B^m place p_j in the stable plane on a fixed triangle scaled by h√N; their transformed projected triangle is of size h, boundedly nondegenerate. Original pairwise distinct transverse constants can be chosen proportional to h√N, hence post-map distance remains at least ch by the least singular value; self lifts still have clearance cN^-1/2. The local distinguished line bits and orientation meet the uniform attachment argument of the preceding construction (for bounded N use a fixed smooth connection instead). Thus W=B^m has singular values comparable to (N,N^-1/2,N^-1/2) and yields the table after substituting h∼ρ,N∼φ/h².

For the near-coplanar example retain the three mutually separated macro neighborhoods of the earlier construction. Use winding columns (N,1,0),(0,N,1),(1,0,0), rounding N to a suitable odd integer or adjusting a bounded factor. The first two are monotone-lap cables with cross-curve α of length comparable to Nh, obtained with a single straight row if Nh fits inside the fixed rectangle and otherwise an odd number of rows of equal length, with the number of rows comparable to Nh divided by the fixed available row length. Set row spacing to a large fixed multiple of h and use round turns of that scale. The rectangle contains the rows because N≤c h^-2. One can choose row length between two fixed multiples of min(Nh,1), at least c h, and the last row ends in an available outward direction. Parametrizing α at speed length(α)/N and wrapping the axial x coordinate N times yields displacement ~h on each lap and maintains the same clearance and differential estimates. End leads use the exterior rows and the disjoint fixed macro coordinate loop for the required unit winding in another direction. All local scaled turns may be chosen smooth with bounded curvature derivative.

For the third carrier choose N (odd) longitudinal lanes between the same two axial locations inside one period, with transverse sites enumerated by a grid snake in a fixed cross-section, spaced by a sufficiently large multiple of h. Use a fixed partial-last-row or a chosen near-rectangle to get any comparable odd count. Alternate their orientations; consecutive lanes meet by scale-h U-turns on their common end. Neighbors in each transverse grid shape are ≥ch apart; turns sharing the same axial end use disjoint neighboring pairs in the snake, and can be confined near those pair line segments outside the longitudinal slab. The closing connector goes through the unused axial seam region from the final lane to the initial lane, winding once along the axis, and can be kept a fixed axial distance from U-turns except in its own outward endpoint collars. The parity ensures net winding +1. It is a separated smooth tube of length ≍N. With the macro-level tree, singular values of the winding-column matrix are ≍(N,N,N^-2) by its determinant and the first two near-orthogonal large columns. This yields the last row.

For the isotropic family use 12 copies of the alternating unit-winding carrier, one in each of the disjoint tetrahedral corridors of the earlier note, with the corresponding symmetric attachment tree. The tensor is isotropic by the exact signed-cyclic symmetry, and the winding sum is a fixed positive scalar times the identity. This gives the first row.

## 4. Exact volume rather than a comparable interval

Here is how to choose the nominal parameters without relying just on order-notation inversion. Start with r in a fixed wide enough window [b h, b' h] of sufficiently small multiples of h, whose endpoints are small relative to all carrier clearances, with b'/b chosen as a sufficiently large absolute constant. For every one of the three families there are constants d,D>0, independent of r,h,N, with d N≤∑ℓ_j≤D N. Connector and node volumes are at most C h² when N is bounded, and in fact O(r²)+O(r³) with a bound independent of b,b' as they shrink using r-scaled collar nodes (the scale-h positions of the attachment tree itself do not depend on r). Increasing N₀ once makes the constants in the following estimates well controlled: V(bh)≤C_hi b² h² N and V(b'h)≥C_lo (b')² h² N. Choose b'/b large enough that C_lo(b')²/[C_hi b²] is larger than all fixed adjacent carrier length ratios (including λ and the bounded odd-integer spacing). Thus the intervals [C_hi b² h² N,C_lo(b')² h² N] overlap on consecutive permitted scales. As h is a fixed large enough multiple of ρ to guarantee reach for the whole r-window, and as the upper count is a small fixed multiple of h^-2, their union contains [Aρ²,φ₀] after choosing A large and φ₀ small independently of ρ. Continuous variation of r gives exactly the desired contained φ; monotonicity is not required. All estimates are within fixed constants, and so remain uniform over that full two-scale window.

The two-variable orders use the true pore volume and interface reach, not a proxy based only on measured throat diameter. The finite rational checker verifies scaling and winding algebra, not the smooth constructions or measured permeability.

    sha256sum -c SHA256SUMS
    python3 check.py | cmp - replay.txt
