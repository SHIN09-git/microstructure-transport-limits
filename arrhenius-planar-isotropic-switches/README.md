# Exact planar isotropy does not force a single Arrhenius dominance switch

Author-checked model result; not independently reviewed or measured. It adds exact macroscopic isotropy in two spatial dimensions to the [multi-switch construction](https://github.com/SHIN09-git/microstructure-transport-limits/blob/01844b2291d3281348e1205ff3813fc0b074b884/arrhenius-power-dominance-switches/README.md), and preserves the two logarithmic sharp orders of the [following note](https://github.com/SHIN09-git/microstructure-transport-limits/blob/f68bc00cd81a8338010948a4bd0ea2e1d61e2665/arrhenius-logarithmic-switch-sharpness/README.md). This does not make a three-dimensional isotropy or connectivity assertion. Known realizability and planar duality background: [Milton and Putinar (2023)](https://doi.org/10.1016/j.exmath.2022.12.005) and [Milton, The Theory of Composites, Ch. 3](https://doi.org/10.1137/1.9781611977486.ch3). Our use is to preserve the activation-switch construction and prescribed fractions under isotropy, not to claim discovery of planar effective-function realizability.

For any positive open contrast band, the number of switches is unbounded at phase-2 fraction 1/2 even among actual finite periodic cells whose effective tensor is scalar at every contrast. At every sufficiently small prescribed nonzero imbalance |2f−1|, the sharp-order maximum grows logarithmically as before. At half fraction the maximal number of alternating switches with a given small sign margin also retains logarithmic order. The statistical/band definitions are unchanged and directions are no longer chosen to optimize the examples.

## Isotropic realization of a symmetric comparison response

Write H_t(x)=x/[x+(1−x)t] and A_t(x)=1+(x−1)t for the two directional layer responses. A finite positive mixture K(x)=Σ ω_j H_(t_j)(x) can be made the first tensor entry of a sequential laminate, with second entry

    [Σ ω_j / A_(t_j)(x)]^(-1) = 1/K(1/x).

To see this, the fine laminates have normals e_1 and tensors diag(H_t,A_t); group them into parallel coarse stripes with normals e_2, so arithmetic mixing applies to H_t and harmonic mixing to A_t. Integer periods of the fine layer in each stripe ensure exact fraction at every approximation scale. Standard local periodic homogenization in each open stripe and the next laminate cell solve give both tensor entries in the scale separation limit. Equivalently one can use local bulk correctors and complementary stream correctors cut off in stripes whose widths go to zero but contain asymptotically many fine periods; for positive x in a fixed compact band uniform ellipticity prevents a boundary-layer penalty in the limit.

For any finite seed approximation, tile each of four equal quadrant squares of a periodic square with full integer-period repeats of the seed, using successive π/2 rotations on successive quadrants. At each finite scale this is a two-phase C4-symmetric geometry: the tensor is exactly scalar, not merely approximately scalar, and the volume is preserved. Taking the block-scale separation limit gives a polycrystal whose local tensors are the corresponding rotations of the seed tensor. In two dimensions, if A(x) is a positive symmetric local coefficient tensor, its planar dual is A^#=Jᵀ A^(-1) J=A/det A, and homogenization commutes with #. This follows by rotating divergence-free fluxes into curl-free fields and conversely, with the affine mean transformed as in the usual planar cell proof. If det A is constant throughout the polycrystal then det A_eff equals that constant. The C4 macroscopic tensor is scalar, so its effective value is the positive square root of the determinant. Taking the fine-seed limit yields

    k_iso(x) = sqrt[K(x)/K(1/x)].

This shows that any limiting directional spectral comparison response satisfying K(x)K(1/x)=1 is unchanged by isotropization. For an actual isotropic two-phase scalar cell the reciprocal identity itself follows directly from planar duality, since reciprocating the phase conductivities takes x to 1/x. No phase-interchange symmetry of the geometry is assumed.

The two-scale passages can be combined by diagonal selection. For each fixed positive contrast the coefficients are uniformly elliptic. Convergence at a finite mesh of contrasts, plus concavity and uniform bounds on larger compact bands from the Wiener bounds, gives uniform convergence of scalar functions on compact bands and secant-based convergence of derivatives at fixed interior points. A continuum ideal comparison with finitely many strict sign constraints can therefore be implemented by a finite C4 cell. Exact volume is preserved in every level, including when approximating the comparison spectrum by finite atoms.

## Positive reciprocal comparison with many strict switches

Set z=(sqrt(x)−1)/(sqrt(x)+1). Choose a closed subband on one side of z=0 inside the desired open band, so v=z² ranges monotonically on a nontrivial interval [a,b] with a>0. Use the same positivity family

    K(x)=sqrt(x) exp[ε F(z)],    F(0)=0,    |F'|≤1 on the disk, |ε|≤1/2,

but choose P(z)=F'(z) to be an **even** polynomial. Then F is odd, so K(x)K(1/x)=1. Positivity of its harmonic-laminate representation follows from the same slit-contour proof as before; at x>0 the phase-power deviation is (ε/2)(1−z²)P(z). Form P_m(z)=S^(-m) T_m(ξ(z²)), with ξ taking [a,b] to [−1,1] and S chosen to bound |P_m|≤1 in the unit disk by the Chebyshev recursion. At the m+1 extrema the signs alternate (with the order reversed on the negative-z subband).

For prescribed δ=2f−1 small and nonzero, P_m(0) has magnitude ≥S^(-m) because zero lies outside the v band; take ε=2δ/P_m(0) and m=floor(log[1/(4|δ|)]/log S). This gives enough strictly alternating signs and the exact slope f at x=1. For f=1/2 use P=z²P_m with ε=1/2, yielding margins ≥c S^(-m) in the subband. Finite atomic approximation to the positive spectrum preserves exact fraction (using small pure weights to adjust the normalized first moment), though the finite directional approximations need not themselves satisfy reciprocity. After isotropization the limiting target does satisfy it, which suffices for preserving sign tests and any strictly reduced margin. The prior upper bounds apply to every geometry including C4 cells. This proves matching logarithmic orders.

One limitation is geometric: both phases may wind longitudinally for the anisotropic seed, but we make no simultaneous winding claim for the final isotropic cell. In two dimensions distinct phase cycles of independent homology can force crossings. No instrument sensitivity, phase topology inferred from a curve, or experimentally attainable smallest scale is claimed.

Run python3 check.py and compare replay.txt. It verifies the two directional laminate formula, the determinant identity in rational examples, and the even-Chebyshev imbalance calibration. No atomistic calculation is substituted for the continuum derivation.
