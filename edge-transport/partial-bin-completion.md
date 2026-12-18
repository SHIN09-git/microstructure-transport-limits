# Sharp directional conductivity intervals from regional phase counts

Research draft; no experimental validation. Fix d>=2, a unit flat torus, an
ellipticity floor 0<eta<1, and a constant loading e. Let (B_j) be a finite
polyhedral partition, modulo null sets. The only observations are the exact
volumes v_j of the high phase in B_j. There is no topology, reach, minimum
length, or voxel restriction. In this class we determine the infimum and
supremum of e·K e, not a simultaneous set of allowable tensors.

For integrable f on B, let T_v(f) and S_v(f) be the integrals of the top and
bottom v measure of f, splitting level sets when necessary. Write
g=e+grad u, with u periodic H^1. Let J range over solenoidal periodic L²
fields, without constraining its mean. The sharp closed outer interval is

    lower = sup_J [2 e·mean J - eta^(-1) ∫ |J|²
                        + (eta^(-1)-1) Σ_j S_{v_j}(|J|²)],
    upper = inf_u [eta ∫ |g|² + (1-eta) Σ_j T_{v_j}(|g|²)].

The first objective is concave and the second convex. Bins with pure data
encode fully resolved portions of the sample. With shape constraints these
remain valid outer bounds; sharpness below uses arbitrarily fine layers.

## Proof

Allow densities theta in [0,1] with ∫_{B_j} theta=v_j, a nonempty convex
weak-* compact subset C of L^infinity. Define
a=eta+(1-eta)theta, r=eta^(-1)-(eta^(-1)-1)theta, and h=1/r.
The binary special case has a=h=sigma. Thus inf_C e·K(h)e is an outer lower
bound and sup_C e·K(a)e an outer upper bound. The standard periodic energy
duality is

    e·K(b)e = inf_u ∫ b|e+grad u|²
            = sup_{div J=0} [2 e·mean J - ∫ b^(-1)|J|²].

For the upper bound swap sup over theta and inf over u using Sion's
minimax theorem: the theta-side is compact convex, the functional is
weak-* continuous affine for fixed u and norm-continuous convex for fixed
theta. For the lower bound swap inf over theta and sup over J, with
norm-continuity and concavity on the solenoidal closed subspace. Evaluating
the linear optimization on each bin gives, respectively, top and bottom
quantiles by the threshold allocation rule. The same sup/inf expressions
prove the claimed convexity/concavity.

To see sharpness for the lower endpoint, choose theta and smooth u with
energy for h within delta of the relaxed infimum. Smoothness is allowed
by H¹ approximation. Partition each B_j into finitely many small interior
cubes plus a leftover of arbitrarily small volume. Replace theta in
each subregion by its average (including on the leftover); this preserves
each v_j, and the piecewise averages converge in L¹ as cube sizes and
leftover volume vanish, by approximation of theta by continuous functions.
Meanwhile g varies uniformly little on each cube. On cube C let g_C be a
constant representative and choose a layer normal n parallel to g_C.
Use a periodic binary laminate sigma(s) with high fraction theta_C and
a bounded periodic primitive xi with xi'=h_C/sigma-1. Add to u the
compactly supported corrector eps |g_C| zeta(x) xi(n·x/eps), where zeta
equals one away from a thin collar. In its core and with g_C in place of
g the corrected gradient is (h_C/sigma)g_C. Its limiting energy density is
h_C |g_C|². The substitution error is controlled by uniform variation of
g, since eta is fixed. For a fixed collar, terms involving eps grad zeta
tend uniformly to zero. The remaining collar contributes O(volume of
collar) for the frozen finite partition, with bounded g and corrector
derivatives. The leftover volume contributes arbitrarily little under
any binary allocation. Thus the actual conductivity is no larger than
the relaxed infimum plus errors that can be made arbitrarily small,
using successively small bins, collars, and periods.

For the upper end choose theta and smooth periodic solenoidal J whose
dual objective for a is within delta of the relaxed supremum (smooth
solenoidal approximation by convolution). Use the same subpartition and
freeze J at J_C. Pick n perpendicular to J_C, and set the skew matrix
M=J_C⊗n-n⊗J_C. Use a periodic primitive xi with xi'=sigma/a_C-1 and
add the row divergence of eps zeta(x) xi(n·x/eps)M. The flux correction
has zero mean and zero divergence, by skew symmetry. In the core and
with J_C in place of J, the corrected flux is (sigma/a_C)J_C and the
limiting reciprocal energy density is |J_C|²/a_C. Bounds on the
substitution error and collars work as before with the reciprocal weights
bounded by eta^(-1). The actual conductivity is therefore no smaller than
the relaxed supremum minus arbitrarily small errors. If the frozen loading
on any cube vanishes, use any n and a zero correction.

For both recoveries, laminate throughout each cube, including its collar.
Periodic averaging of bounded layer functions against integrable test
functions follows by rotation and one-dimensional periodic averaging.
The raw cube high volume therefore differs from theta_C |C| by o(1).
For 0<theta_C<1 both labels occupy a positive limiting measure in an
outer shell where zeta vanishes on a neighborhood. Relabel a subset
there of size equal to the raw discrepancy; its measure is o(1), so
the corresponding trial-energy error is o(1). Pure cubes need no
correction. On each leftover choose a binary subset of its prescribed
measure, which is possible by nonatomicity. Thus v_j are satisfied
exactly, not just recovered in the limit. This concludes sharpness
for the closed directional interval. It does not require exact endpoints
to be realized by finite-feature completions.

## Consequences and calibration

For parallel full transverse slabs with widths w_j and fractions p_j,
define A_j=eta+(1-eta)p_j and H_j=1/[eta^(-1)-(eta^(-1)-1)p_j].
One may average theta over transverse translations: the h-energy is
convex in theta (dual representation) and the a-energy concave (primal
representation). For one-dimensional b(x), its tensor is diagonal with
harmonic axial and arithmetic transverse entries, by direct cell
minimization. Jensen's inequality on every slab then shows that for each
relaxed extreme it is best to make theta constant within each slab:
in h, the axial resistance is already fixed, and its transverse entry
is minimized; in a, the transverse entry is already fixed, and its axial
entry is maximized. Hence, writing e=(e_x,e_perp),

    lower = e_x²/(Σ w_j/H_j) + |e_perp|² Σ w_j H_j,
    upper = e_x²/(Σ w_j/A_j) + |e_perp|² Σ w_j A_j.

This is a calibration against the classical harmonic/arithmetic laminate
bounds, not a separate novelty claim. The general theorem allows bins of
arbitrary polyhedral shape. When a thin cross-section is resolved only
through finitely many noisy readings, the theorem does not say those
readings recover exact regional phase counts.

Refining bins can only tighten the interval. For nested resolving exact
partitions with maximal diameter tending to zero, let chi be the phase
giving the observations and let p be its cell averages. Every feasible
theta satisfies ||theta-chi||_1 <= 2||p-chi||_1: on a bin the left side
is bounded by 2 min(v_j,|B_j|-v_j), and the integral on the right before
multiplying by two equals 2|B_j|p_j(1-p_j). Cell averages converge in L¹,
by continuous approximation. Using the true primal cell field as test in
the upper relaxation and true dual cell field in the lower relaxation
shows both endpoints converge to e·K(sigma_chi)e. Indeed a_theta and
r_theta are affine functions of theta; their errors paired with these
fixed integrable squared fields tend uniformly to zero, by truncation
and the uniform L¹ bound. This is an exact-information consistency
statement, not an instrument cost or rate.

Provenance: the minimax exchange is Sion (1958), DOI
10.2140/pjm.1958.8.171. The harmonic/arithmetic layers and two-field
energy principles are classical; the claimed contribution here is the
exact directional completion rule for finite regional counts.

In fact every strictly interior interval value is realized. For any two
binary completions, remove a fraction t of their first set difference and
add the same fraction t of the second difference in each bin, using nested
subsets parametrized continuously by measure (e.g., quantiles of the first
coordinate). This is an L¹-continuous path of feasible binary completions.
At every point of the path, use that point's own fixed primal and dual
optimizers as opposite-sided comparison fields. Uniform ellipticity and
truncation of their squared norms show energy continuity along the path.
Pairs arbitrarily close to the sharp endpoints and the intermediate value
theorem give the claim.

For a useful structural check, write the global Voigt and Reuss bounds
as A_bar|e|² and H_bar|e|² and assume e≠0. The upper endpoint equals the
global Voigt bound precisely when some feasible density has
e·grad theta=0 distributionally. Indeed the relaxed maximum is attained
by weak-* upper semicontinuity (infimum of continuous affine energies);
e·K(a)e achieves the constant-gradient trial energy exactly iff that
gradient is stationary. The lower endpoint equals the global Reuss bound
precisely when some feasible density has curl(r_theta e)=0 distributionally,
where curl means all antisymmetric coordinate differences. The relaxed
minimum is attained by weak-* lower semicontinuity (supremum of continuous
affine energies), and achieving the constant trial flux
J=H_bar e entails that r_theta J is the affine-plus-periodic gradient
field (conversely, a closed periodic field with mean e has that form).
These criteria expose when regional data strictly tighten a classical
bound, but are not a cheap algorithm to discover an optimal partition.
