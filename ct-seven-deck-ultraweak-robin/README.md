# Weakly reactive and inert inclusions: a dipole-to-charge crossover beyond the same seven phase words

Research draft, author-side checked. Separate the common absorbing background material from the varied inclusions (the two specimens have the same background chemistry and the same varied-inclusion chemistry). Then the exact seven-point matched media retain different mean pore lifetimes even when the varied spheres are perfectly **reflecting**. In this regime the surviving effect is eight near-neighbor dipoles rather than monopoles. If only the varied surface reactivity is alpha=D_0 eps w/(2 delta²) with 0≤w≤W fixed bounded, the mean-lifetime separation has size
\[
 R_A(0)-R_B(0)\asymp \varepsilon^{24}\delta^{-21}\bigl(1+(w/\delta)^2\bigr)>0
\]
by taking sufficiently small slot spacing delta first, then small sphere radius eps at that spacing. The crossover is w of order delta. The fluid has uniform molecular diffusivity; the common background is perfectly absorbing, the varied spheres Robin with the stated alpha. This is not an all-reflecting medium of infinite lifetime, does not require a larger uniform surface reaction in one specimen, and is not a measured transport law.

## Common background and a transverse incident gradient

Retain the eight-slot CRT construction and its fine shifts from the [sphere parent](../ct-spherical-seven-deck-67pct/README.md), with old absorbing spheres outside clear cylinders. A common transverse displacement of every candidate row within its cylinder does not change its finite catalog matching or any relative center distances. The entire oriented colored words of length <=7 (old absorbing phase, varied inclusion phase, pore) still match: detector/carrier deck equality holds for all varied assignments, and the identical old background is invariant under all fine catalog translations. The total 67% solid fraction and connected pore are maintained as in the original construction. A alone has one fully occupied eight-slot cluster.

Let u_0 be the reference mean survival with only the hard absorbing background, extended as a function in its pore. The same uniform interior estimates as in the [hard-trap mean calculation](../ct-seven-deck-hard-trap-mean/README.md) hold in the fixed clear cylinders, and u_0 has a positive lower bound there. Average u_0 over its fine x-period delta. In the transverse disk of a clear cylinder the average solves −D_0 Delta_transverse ubar=1. On a circle of radius half the clear radius, the divergence theorem gives a point at which the outward derivative has magnitude at least radius/(2D_0). Put all varied rows at that transverse point in their respective cylinders. The real transverse gradient differs from the averaged transverse gradient by O(delta), from interior mixed derivative bounds and fine periodicity. The longitudinal derivative has mean zero in x and size O(delta), by its derivative bound and periodicity. Fine shifts make the value u_0 and the gradient g at every candidate center identical. In particular |g_perp| is uniformly bounded below, and |g_x|=O(delta). The allowed common displacement can be chosen for each adjusted background. This is a model design, not a statistical assumption about a random catalyst.

## Local moment expansion

Use the Robin surface single-layer and extension identities from the [finite surface-rate result](../ct-seven-deck-robin-crossover/README.md), now at s=0 with the common background kept hard. They are algebraic identities on the reference pore and do not require its boundaries to use the varying Robin coefficient. In unit angular densities the isolated map has harmonic eigenvalues
\[
 D_0\varepsilon(2l+1){b-l\over b+l+1},\qquad b=\alpha\varepsilon/D_0.
\]
With alpha as stated, b=eps² w/(2 delta²) tends uniformly to zero at fixed delta for bounded w. Thus the physical monopole and dipole transfers from a regular incident value and gradient are, to leading order,
\[
 Q=(2\pi D_0)\varepsilon^3(w/\delta^2)\,u,\qquad
 p=-(2\pi D_0)\varepsilon^3\nabla u.
\]
For the dipole, apply the l=1 eigenvalue −3D_0 eps/2 to eps omega·grad u and use integral omega_i omega_j d omega=(4 pi/3)delta_ij when taking its physical moment. The monopole is the l=0 eigenvalue times 4 pi. For w=0 there is no scattering monopole, but the known removed Poisson source still contributes a constant O(eps³) in the extension identity.

One can justify this moment reduction without treating the sphere as a point boundary. As in the weighted surface proof, rescale each angular deviation from constants by eps. Under this rescaling all isolated maps have size O_M(eps³), including the constant map in the present range of w. A smooth intersphere boundary kernel has limits after rescaling: its constant/constant entry is G, its mixed entries are the first derivatives, and its two deviation entry is omega^T (D_x D_y G) omega'. All higher angular harmonics in these kernels and in the rescaled incident fields occur only in O_M(eps) corrections, uniformly for bounded w, by Taylor's formula with uniformly bounded derivatives at fixed spacing. The same statement holds for the scaled regular self blocks (only distinct-center links are needed for leading order). The small-support Neumann series is then convergent; all terms with at most seven distinct varied sphere labels cancel by the full center deck at actual eps. Thus leading terms are exactly eight distinct sphere visits, with errors o_M(eps^24) for this finite transition calculation. Chains with at least nine scattering vertices cost at least eps^27, with a constant at fixed M.

## Positivity of the local charge and dipole sectors

For site-index difference d along the full eight-slot row, the singular Newton charge/axial-dipole interaction, after factoring physical constants and slot powers, has entries
\[
 K(d)=\begin{pmatrix}
  1/|d| & d/|d|^3\\
  -d/|d|^3 & -2/|d|^3
 \end{pmatrix}.
\]
The transverse dipole block is |d|^-3 I, and it decouples from both charge and axial dipoles in the singular leading kernel. All ordinary regional corrections to these free Newton terms and their derivatives are bounded at the centers as in the earlier hard-mean result.

For the pure transverse chain there are eight dipolar polarizabilities (each negative, so product positive), seven Hessian links (transversely positive) and two transverse gradient endpoints. This gives positive coefficient at order eps^24 delta^-21. For paths with **both endpoint charges**, let P(w) be their dimensionless summed amplitude with each vertex map diag(w,−1), each intervening kernel K(d), summed over all permutations of the eight slots. Exactly compute it using a finite path recursion over subsets and two terminal types:
\[
 P(w)=\sum_{j=2}^8 p_j w^j,\qquad p_j>0.
\]
The checker verifies positivity of every rational coefficient, including p_2 and the all-charge p_8. The two charge endpoints account for the missing angular derivatives there; with the alpha scaling each contributes one extra inverse delta compared with a derivative endpoint, giving overall eps^24 delta^-23 P(w). The incident value u_0 is uniformly positive. For fixed bounded w this charge strength is comparable to w². Paths mixing one charge and one axial derivative endpoint cancel in the leading local sum by reflecting all eight slot indices r→7−r (only the odd number of mixed kernels changes sign). Paths with both axial derivative endpoints have magnitude O(delta²) relative to the size of the pure transverse term, since g_x=O(delta) and their dimensionless polynomial remains bounded. They are not presumed positive. No other local leading coupling to a transverse endpoint is possible.

For uniformity through w=0 put Xi=w/delta. A regular correction or any cross-macrocell link loses at least one power of delta against its singular local link. With zero, one or two charge endpoints the corresponding magnitude relative to eps^24 delta^-21 is bounded by C delta times, respectively, 1, Xi or Xi², since all interior vertex charge weights are bounded. Thus these errors are O(delta(1+Xi²)). The extension's affine interior source and the removed interior-volume endpoint terms do not invalidate the comparison: a new endpoint label carries an O(eps³) monopole with no delta^-2 enhancement and no derivative. A chain with such an endpoint and other derivative endpoint therefore loses one delta relative to the dipole term, and another charge endpoint can multiply by at most Xi. A chain with two such endpoints loses two powers. The same-label diagonal interior correction carries an additional O(eps²). Shorter chains with at most seven distinct labels are exactly matched before any of these bounds. These observations bound all source/removal differences by O(delta(1+Xi²)) in the same normalized units, plus o_M(1) as eps→0. This also shows why simply discarding the affine interior source as higher order in eps would be incorrect here.

The positive local terms therefore dominate after choosing delta sufficiently small, and then eps sufficiently small at that delta. The alternating inverse sign of the eight-site main charge chain is minus in the **loss from the reference response**, so it gives the displayed positive A-minus-B survival difference. The result separates actual reflecting/weakly reactive inclusions in a common reacting pore medium and does not rely on a lower bound on the varied coefficient. It neither claims a response ordering at every physical time nor a manufacturing tolerance.

    sha256sum -c SHA256SUMS
    python3 check.py | cmp - replay.txt
