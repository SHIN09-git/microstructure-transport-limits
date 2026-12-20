# All-direction thermal cutoff: one eigenvalue optimization, not axis checks

Author-checked research note; not peer reviewed. This follows the [directional tensor result](../rotated-tensor-thermal-memory-cutoff/README.md) for a homogeneous tensor-valued Stieltjes conductivity K, with positive definite values on s>0 and a normal n. Let H(s) be the full tangential Schur complement of the normal scalar block. Let r₀ be the lowest rate in the support of the full tensor trace measure, with ∞ for no memory. For fixed magnitude q, *all* tangential directions have positive Stieltjes relaxation if and only if

    0 ≤ q ≤ q_all = sup_{0<x<r₀} Cx/λ_max[H(−x)].

An empty gap means q_all=0. If no memory is present the cutoff is infinite. Checking the principal coordinate axes can give too large a cutoff, even with diagonal K at all frequencies.

### Proof

For each tangential unit e, h_e=eᵀH e is Stieltjes by the same Schur complement argument as the directional theorem. The corresponding compressed support edge is at least r₀. Since h_e(−x)≤λ_max H(−x) on the shared gap, the directional cutoff is at least q_all. Passing at equality follows from that theorem. For necessity with 0<r₀<∞, take q>q_all, and put

    F(e,x)=Cx−q eᵀH(−x)e,  G(x)=Cx−q λ_max H(−x).

Each F is concave in x on [0,r₀), since its scalar Stieltjes representation gives a convex h_e(−x). H(−x) is nondecreasing in Loewner order there, and G is concave. It satisfies G(x)≤−δ<0 uniformly, where one may take δ=(q−q_all)λ_max H(0)>0. These statements include x=0 by continuity within the open spectral gap.

On each truncated interval [0,L], L<r₀, maximize G at x_L. There is a unit e_L in the top eigenspace of H(−x_L) such that F(e_L,·) attains its maximum there as well. To see this, the left and right derivatives of λ_max H(−x) are the minimum and maximum of the derivative Rayleigh quotient restricted to that eigenspace, respectively; this follows by expanding H at x_L and taking convergent subsequences of nearby maximizing unit vectors. Hence at an interior maximizer C/q lies between these derivative extremes, and a unit vector in that eigenspace attains it. Concavity gives the claimed F maximum. At x_L=0 choose the largest derivative, giving nonpositive F right derivative; at x_L=L choose the smallest, giving nonnegative F left derivative, and concavity again suffices. It follows that F(e_L,x)≤−δ for all x≤L. Compactness as L↑r₀ yields e_* satisfying this bound throughout the gap.

There may be exceptional directions whose compressed spectrum starts strictly later than r₀. Directions with edge exactly r₀ are nevertheless dense: if the normal already has edge r₀ every direction works; otherwise for each of countably many arbitrary neighborhoods of r₀ the set of tangential vectors annihilating its nonzero positive tangential spectral mass is a proper linear subspace, and the complement of their union is dense. We can perturb e_* to such a direction while preserving F<0 throughout the gap. Choose x₀ close enough to r₀ that C(r₀−x₀)<δ/4. On [0,x₀] use uniform continuity in e; beyond x₀ monotonicity of h_e(−x) bounds F(e,x) by F(e,x₀)+C(r₀−x₀). This gives a direction with true cutoff strictly below q: since h_e is nondecreasing and Cx/h_e tends to at most q−a positive constant when h_e is bounded, the uniform F margin suffices in that case; if h_e diverges at r₀, the ratio tends to zero, and its supremum occurs away from that end. For r₀=0 a dense set of directions has zero cutoff directly. If K has no memory all directions pass by the constant directional theorem. No claim is made for an angularly averaged detector.

### A diagonal example where the worst direction is oblique

Take C=1, normal multiplier 1/(s+1), no normal–tangential cross terms, and H(s)=diag(1/(s+1),3). Then r₀=1 and the two axes separately pass up to 1/4 and 1/3. But the largest-eigenvalue optimization uses max{1/(1−x),3}, and its maximum x/λ_max is 2/9 at x=2/3. The equal-weight oblique direction attains that same, smaller cutoff: its h_e=1/[2(1−x)]+3/2 has derivative matching C/q at 2/3. This obstruction is not due to measurement noise or direction-dependent support edges.

Replay: python3 check.py | cmp - replay.txt. The rational checker verifies the example; the proof is dimension-independent in the tangential plane.
