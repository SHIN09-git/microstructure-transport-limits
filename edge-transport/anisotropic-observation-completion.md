# Directional completion from finite observations with many anisotropic phases

Research draft; continuum only. Fix d>=2, a flat unit periodic cell,
and a finite list of uniformly positive definite symmetric constant
conductivity matrices A_1,...,A_q. No two phases need be isotropic or
share eigenvectors. A phase assignment is a map x↦i(x). Observations
constrain ∫ Phi_{i(x)}(x) to a compact convex set B⊂R^m, for known bounded
measurable vectors Phi_i. Feasibility for relaxed densities is assumed.
Define p=(p_i) in the measurable simplex, A_p=Σ p_i A_i and
R_p=Σ p_i A_i^(-1). Then the sharp closed interval in each direction e
is

    L = min_p e·K(R_p^(-1))e,       U = max_p e·K(A_p)e,

with p constrained by ∫Σ p_i Phi_i ∈ B. Equivalently, if
h_B(y)=sup_{b∈B}y·b,

    U = inf_{u,y} [h_B(y)+∫max_i((e+grad u)·A_i(e+grad u)-y·Phi_i)],
    L = sup_{div J=0,y} [2e·mean J - h_B(y)
                              +∫min_i(y·Phi_i - J·A_i^(-1)J)].

The extrema in p are relaxed extrema, not promises that both finite-scale
endpoints are attained by actual phase partitions, and every direction
may use a distinct construction. An exact tensor G-closure is not claimed.
Unlike regional or binary scalar corollaries, this version permits
multiple anisotropic phases with arbitrary finite linear phase data.

## Variational bounds

The periodic primal and complementary principles extend to SPD
matrix fields by completing the square, with trial classes unchanged.
Using these principles and weak-* compactness of the constrained simplex,
Sion minimax interchanges the trial fields and p. The positive/negative
linear observations can then be dualized with a free multiplier using
Sion on the compact product of the simplex and B, as in the binary case.
The unrestricted pointwise linear optimization over the simplex
evaluates to max_i or min_i. The relaxed extrema in p are attained by
weak-* semicontinuity (respectively a supremum or infimum of continuous
affine functions). In a pure phase A_p=R_p^(-1), so the displayed
interval bounds every admissible pure completion.

## Local directional recovery with hierarchical layers

Fix constant fractions p on a cube and frozen macroscopic payoff
gradient g for the lower end. Fix the common flux j=R_p^(-1)g.
For each phase set g_i=A_i^(-1)j; a block of phases S has target
g_S=Σ_{i∈S} (p_i/p_S)g_i and macroscopic voltage gradient g_S. At a
merge of disjoint child blocks S,T having positive weight, layer them
in proportions p_S/(p_S+p_T) and p_T/(p_S+p_T), normal parallel to
g_S-g_T (arbitrary normal if equal). The two gradients are compatible
because their jump is parallel to that normal; their average is the
parent gradient. Implement this with the bounded periodic primitive of
the zero-mean normal jump, times the period, and a cutoff to the
parent region. On the interiors put the next generation of layers
until individual phases are reached. The limiting core energy is
Σ_i p_i g_i·A_i g_i = g·R_p^(-1)g.

For upper-end reciprocal recovery, freeze a trial flux J and set
g=A_p^(-1)J, J_i=A_i g. Block J_S are the corresponding averages.
At each merge the layered jump J_S-J_T must be tangent to the layers.
Pick a normal perpendicular to this jump; d>=2 suffices, including
zero jump. To implement the piecewise constant flux jump via a
solenoidal correction, let D=J_S-J_T and put
M=D⊗n-n⊗D. Use the divergence by rows of the skew matrix
eps zeta xi(n·x/eps)M, with periodic derivative taking the two
values that produce the respective child offsets from their weighted
mean. This preserves the solenoidal constraint and mean even in
collars. The limiting reciprocal core energy is
Σ_i p_i J_i·A_i^(-1)J_i = J·A_p^(-1)J.

Here is the order of approximation. At one merge, choose a thin collar
with arbitrarily small measure, then a parent period so short that
eps grad zeta is small and core phase proportions are arbitrarily
accurate (by periodic averaging). For fixed parent period there are
only finitely many core slabs inside the cube. In those open interiors
choose compact interior subdomains losing arbitrarily small measure
and iterate with still thinner new collars and periods. There are
only finitely many generations, at most q-1 along a path. Pure
fractions skip the merge. Every added local correction is compactly
supported, with gradient or flux amplitude bounded by a constant
controlled by ellipticity, q, and the frozen vectors; the cutoffs
introduce no growth when the period is chosen small after each
cutoff. Assign arbitrary phases on leftover collars. As all errors
vanish, the indicator of phase i converges weak-* to p_i on the
cube, since each merge averages to the displayed proportion against
any finite target list of integrable tests, applied successively with
earlier periods fixed. The two trial energies converge to the desired
local expressions. Approximate variable p by fine-cube averages and
smooth trial fields by their values on each cube; the bounded trial
fields and uniform ellipticity give global recovery up to arbitrary
errors. The smooth global solenoidal trial can be obtained by
convolution. Thus the global raw labels can be chosen to approach
each p_i against any finite predetermined list of tests and achieve the
relaxed energy with bounded trial fields. Independent samples are not
meant; the layer periods are ordered deterministic approximations.

## Exact observation correction on the active-label support

For every x let I(x)={i:p_i(x)>0}. The raw assignment uses inadmissible
labels on a set whose volume tends to zero: test its i-indicator
against 1_{p_i=0} and sum over i. On these points replace the label by
any supported one (e.g., the first), perturbing bounded trial energies
and moment errors by o(1). Define V by the essential span of
Phi_i-Phi_k on {p_i p_k>0} over all pairs. At almost every x all changes
within the active simplex have observation increment in V, since
coefficient differences sum to zero. The remaining correction problem
is therefore in that subspace, with no assumption that the data lie
in an interior of the full observation body.

Choose a reserve E of arbitrarily small measure divided into finitely
many disjoint E_s, with a pair (i_s,k_s) on each such that both
coordinates have a common positive slack, and
∫_{E_s}(Phi_{i_s}-Phi_{k_s}) form a basis of V. To do this choose
independent essential values from the finite list of pair-difference
ranges; take disjoint-in-value sufficiently small neighborhoods when
the same pair occurs, and pick sufficiently small disjoint subsets of
the respective positive-measure preimages. Even for overlapping
preimages across pairs, take each selected volume smaller than the
minimum of all original candidate volumes divided by twice the finite
number of choices, so no later preimage is exhausted. Positive pair
slack comes from restriction to {min(p_i,p_k)≥alpha_s}. With E held
fixed let the raw assignments converge for the moment tests including
1_{outside E}, plus the support tests above. The residual on the
complement tends to zero and belongs to V. Choose a small signed transfer
between i_s and k_s on each E_s to correct it exactly, which is possible
for sufficiently fine scales because the corrections solve a fixed
invertible system in V. If V=0 choose no reserve.

Purify the relaxed distribution on E with the corrected m observations,
retaining the active supports. Its weak-* compact convex feasible set
has an extreme point. If it is not pure, some pair of phases is
simultaneously bounded below by a positive amount on a set of positive
measure. Split that set into m+1 pieces; a dependence of their pair
moment vectors gives a two-sided oppositely signed perturbation of
the two coordinates preserving all measurements and the simplex,
a contradiction. The pure replacement on E costs O(|E|) tested
energy, since the fields are uniformly bounded. The final observation
agrees exactly with the original feasible p, and both directional
relaxed endpoints are approached. This proof does not require strictly
feasible observations or full dimension of B, and is silent about
manufacturing or the recovery scale.

The duality and Sion (DOI 10.2140/pjm.1958.8.171), sequential layering
and atomless purification are established methods. The assertion here
is the finite-observation directional completion rule and recovery
under arbitrary exact finite constraints.
