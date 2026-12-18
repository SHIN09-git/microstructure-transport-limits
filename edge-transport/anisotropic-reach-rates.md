# Anisotropic point-query rates and a directional no-measurement criterion

Research draft. Fixed positive definite symmetric constituent matrices
A_0,A_1 need not commute or be Loewner ordered. Let the periodic
two-phase interface be C² with known reach at least rho>0. In any
dimension d≥2, a unit direction e with (A_1-A_0)e=0 needs **no phase
information**: K e=A_0 e for every measurable phase map. For any other
fixed e, deterministic relative conductivity prediction has worst
asymptotic label-query complexity Theta(epsilon^(-(d-1)/2)). The
randomized complexity at constant confidence in d=2 or 3 is
Theta(epsilon^(-2(d-1)/(d+3))). These statements concern a single
fixed load. Upper constants can be chosen independent of scalar phase
contrast when A_i=sigma_i B_i with known uniformly bounded normalized
anisotropy m_0 I≤B_i≤M_0 I (0<sigma_i). The lower constants for the
nontrivial-e case can depend on the fixed tensors, reach and e.
Neither phase shape measurement nor PDE solve time is included.

Here and below take rho≤1/8 without loss of generality by lowering the
prior if necessary; the lower examples can always choose slab
fractions with both slab thicknesses larger than 2rho.

## Weighted transmission estimates without phase ordering

The no-query direction follows immediately: A(x)e is a constant
vector where A(x) is the local phase tensor. The potential of constant
gradient e solves the cell problem, so its mean flux is that same
vector. No geometric hypothesis is needed for this claim.

For general directions the scalar [weighted transmission argument](
https://github.com/SHIN09-git/microstructure-transport-limits/blob/d5f60c30c7bf02e5c16a97fcba1ebf4c4c65b3f2/edge-transport/contrast-uniform-randomized.md)
has an anisotropic extension. In a scaled uniformly controlled
graph chart flatten the interface by any uniformly C^{1,1} graph
coordinate map. Its matrices below and above the flat interface
have the form sigma_i C_i, with C_i uniformly elliptic and Lipschitz
independently of sigma_i. The two C_i need not agree at the
boundary and tangential-normal entries need not vanish.

Reflect the lower potential to the upper side after scaling U_i by
sqrt(sigma_i), then rotate into
the Dirichlet combination (sqrt(sigma_0)v_1-sqrt(sigma_1)v_0) and
the Neumann combination (sqrt(sigma_1)v_1+sqrt(sigma_0)v_0), each
divided by sqrt(sigma_1+sigma_0), using phase 1 for the upper side.
The first component has zero trace; the second has zero conormal
for the rotated system by the original flux transmission, with the
sign reversed on reflection of the lower half. The rotated half-system
is strongly elliptic with uniform constants by orthogonality. Extend
the first component oddly and the second evenly, with coefficient
conjugation by the component parity matrix and the spatial reflection.
The weak formulation uses a zero-trace Dirichlet test and the
zero-conormal Neumann test, so there is no interface source. Unlike
the scalar normal-chart proof, the extended coefficients here may
jump across the plane: use the flat two-layer piecewise-Hölder
interior estimate rather than a globally Hölder estimate. A primary
source is [Li–Nirenberg, Comm. Pure Appl. Math. 56 (2003), Theorem 1.1
and its local flat-layer formulation](https://doi.org/10.1002/cpa.10079).
All its chart-scale constants here are independent of the sigma_i:
ellipticity, piecewise Hölder norms and flat interface are uniform.
Subtract componentwise constants in the full reflected system for the
local gradient estimate and use Poincaré, giving an upper bound by its
local gradient L² norm. Orthogonality and the weighted scaling then
give ess sup sigma_i |grad U_i|² ≤ C k in the reference geometry,
where k=e·K e; the geometric/normalized-anisotropy factor C is uniform
in scalar contrast. Away from interfaces, use the interior
single-phase harmonic-system estimate on fixed-radius balls.

## Geometric reconstruction and asymmetric shape weight

Apply the deterministic phase reconstruction to obtain a signed
geometric envelope and smooth it to a reference as in the fixed
[scalar randomized theorem](https://github.com/SHIN09-git/microstructure-transport-limits/blob/01dfe689f737361ca82222db5369b0a85cf2accf/edge-transport/randomized-reach-probing.md).
This uses only binary labels, not local conductivity ordering:
the reconstructed reference has common graph bounds, and the
actual high-label region is its signed displacement u with
|u|≤C h and |grad u|≤C sqrt(h) (constants for fixed reach). The
terms “high label” and “reference positive expansion” refer just
to phase 1, not superiority in Loewner order.

Use the same width-O(sqrt(h)) collar and periodic map T=id+V from
reference to true. If A_0(x) is the matrix field of the reference,
the pulled-back A is det DT (DT)^(-1) A_0(x) (DT)^(-T), bounded below
by c sigma_i I in phase i. Its linear energy term under the reference
field g is the integral of the stress

    (g·j) I-2 g⊗j,          j=A_0(x)g,

against DV; the matrix is divergence-free by symmetry of A_i and g
being a gradient, j divergence-free. At the interface its tangential
traction jump vanishes since g_t is common and j_n is common. The
remaining normal weight is

    W = [g·j - 2 g_n j_n]_{phase 1 minus phase 0}.

This generally has either sign. Each term is bounded by C sigma_i
|g_i|², hence |W|≤C k independently of contrast. Completing the
weighted quadratic under the pullback as in the scalar note, using
the local contrast-uniform weighted estimate and the collar volume,
gives

    k_actual = k_ref + ∫_Γ W u dS + O(k_ref h^(3/2)).

For deterministic prediction |∫W u|≤C k_ref h, so return the
reference value with that relative bracket, using
O(h^(-(d-1)/2)) reads and h of order epsilon. This replaces scalar
monotonicity when the tensors are not ordered. For randomized
prediction, the one-label estimator from uniform height in the
signed normal band remains unbiased even for signed W, and its
absolute bound is C k_ref h. Its concentration and the deterministic
small-collar error give exactly the same upper rate in d=2,3.
Relative brackets have k_actual/k_ref bounded close to one uniformly
in contrast for small h. All scalar-contrast uniform constants may
depend on the fixed normalized anisotropy range, geometry and dimension.

## Lower rates for every nontrivial load

Let k(p) denote the scalar energy of an exact planar laminate with
phase-1 fraction p and a coordinate-axis normal n. In such a
laminate g_i=e_t+a_i n are constant per phase, with weighted mean e
and equal current j_n. Those two linear equations solve by positive
normal conductivities; hence k(p) is rational and analytic on an
interval containing [0,1]. It has endpoints e·A_0 e,e·A_1 e.
If those endpoint values differ, choose any coordinate normal and
k is nonconstant. If they agree but (A_1-A_0)e≠0, choose a coordinate
normal with n·(A_1-A_0)e≠0. Then the constant trial gradient e has
unequal normal currents and cannot be the unique minimizing
gradient for 0<p<1; its energy is the common endpoint bound, so
the strictly smaller minimum implies k is nonconstant. In either
case some p∈(2rho,1-2rho) has k'(p)≠0. Under unit expansion of one
planar face, this derivative is its constant shape weight W_*,
by the same shape calculation (or differentiating the exact
laminate formula). This selects a fixed eligible slab and a
genuinely sensitive loading even when constituent quadratic forms
happen to agree on e.

On one face place disjoint independent smooth nonnegative bumps of
tangential scale r and amplitude a=gamma r²; any subset retains
reach≥rho for small fixed gamma. The local collar calculation about
this known flat slab, now of width r, gives

    k_bits = k(p)+ W_* a r^(d-1) (∫phi) (# enabled) + O(a²/r).

Each query reveals at most one supported bump bit, even if it is
upgraded to fully reveal that bit. The energy remainder is uniform
over all subsets (gradient of the deformation O(a/r) on a support
of volume O(r), with fixed known reference fields). For the
deterministic lower run the algorithm on the base slab, enable
unqueried bumps, choosing at least half by the untouched supports
if fewer than half the possible probes are made. The linear
energy shift is of order a, versus remainder O(a²/r)=O(r³)=o(a),
and transcripts are identical. Set epsilon proportional to a for
the deterministic exponent. For d≤3 with fair independent enabled
bits, after observing fewer than half the bits the remaining
binomial count has individual probability O(N^-1/2) with
N∼r^(1-d). Its conductivity spread is of order
|W_*| a r^{(d-1)/2}; the ratio of the deterministic remainder
to that spread is O(gamma r^(1-(d-1)/2)), made small by
fixing a sufficiently small gamma. Apply binomial anti-concentration
as in the scalar theorem to a fixed seed conditioned on its
transcript, then average over seeds. Set epsilon proportional to the
spread to obtain the claimed randomized power. These local examples
do not say a generic anisotropic contrast can be calibrated or sensed
from sparse labels without the geometric prior.
