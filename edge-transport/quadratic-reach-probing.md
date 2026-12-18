# Deterministic conductivity probing at the curvature-limited sampling rate

Research draft. On the flat periodic unit cell in d≥2, a binary
conductivity field takes values eta and 1 with 0<eta<1. Assume the true
high/low separating interface Γ is C² and has known reach at least
rho∈(0,1/8]. Phase labels at chosen exact coordinates are the only
queries. No registered model, tomography, topology, expensive side
measurement, or lower bound on eta enters the upper result.

We construct two explicit phase maps bracketing the true conductivity
tensor with common relative width at most 1+ε, using at most

    C_d [rho^(-d) + area(Γ) rho^(1-d) ε^(-(d-1)/2)]

phase reads, for 0<ε≤1. The cost of evaluating the two deterministic
effective tensors is separate. For fixed rho and eta=1/2, every
deterministic algorithm promising such a bound for even one direction
has worst query count Ω_d,rho(ε^(-(d-1)/2)). Thus the exponent in ε
cannot be improved in this oracle/geometry class; this is not a lower
bound against randomized methods, a contrast threshold, or an
instrument cost. An earlier first-order reach method samples an
O(h)-tube with an h-grid. Here the interface is read on tangential
steps of order sqrt(rho h), and *no* logarithm in h is lost in
vertical bisection.

## Coarse phase catalog and explicit chart axes

Choose h_0 the largest dyadic mesh side with q=sqrt(d) h_0 ≤ rho/(10^6 d²).
Read every cube center. Let C contain those centers with an opposite
center within 5q, and mark all coarse cubes whose centers are within
5q of C. For x∈Γ the two normal points x±2q n have opposite labels;
rounding each to a center moves at most q/2, and gives an opposite
pair at distance at most 5q. Hence d(x,C)≤(5/2)q. Conversely each
member of C is at distance at most 5q from Γ, since its opposite
pair is joined by a shortest path crossing Γ. Consequently unmarked
cubes are homogeneous, marked center points are at distance ≤10q from
Γ, and their union is in the (21/2)q tube. If C is empty, Γ is empty
and the field constant. The normal-coordinate volume formula gives
number of marked cubes ≤C_d area(Γ) h_0^(1-d).

Let d(x) be signed distance positive outside the high phase. Compute
d_0(x) by giving dist(x,C) the label sign of x's coarse cube center.
Where this sign is correct, the unsigned distance functions differ by
at most 5q, by the Hausdorff bound. Where the sign is wrong the point
is within q/2 of Γ since the center has the opposite sign, so even
then |d_0-d|≤6q. Boundary labels can be chosen either way. This constructs
a deterministic uniform signed-distance surrogate from the coarse reads,
without recovering a differentiable surface.

At a marked center c, use central differences of d_0 at c±L e_i with
L=rho/(100 sqrt(d)), and choose the coordinate i of largest absolute
difference quotient. In this neighborhood the signed-distance Hessian
norm is at most 2/rho: it follows from the normal-tube curvature formula
and |d|<rho/2. Each estimated partial derivative differs from the true
one at c by at most 6q/L+L/rho<1/(50 sqrt(d)).
Since |grad d|=1 at c, the chosen coordinate and sign therefore satisfy
|∂_i d(c)|≥(1-2/50)/sqrt(d), with its sign correctly identified.

Use a cylinder about c aligned to that axis, with vertical half-length
ell=rho/(50 sqrt(d)) and a transverse coordinate cube with half-width
b=ell/(20d). Every point in the cylinder is within
ell + sqrt(d-1)b of c; in that set the Hessian bound and the previous
derivative inequality give |∂_i d|≥1/(2 sqrt(d)) with fixed sign.
At every transverse coordinate, the signed distance at vertical zero is
at most 10q+sqrt(d-1)b in absolute value, which is <ell/(4 sqrt(d)).
The signed distances at the two vertical ends thus have opposite signs.
The unique interface in this closed transverse cube times vertical band
is a C² graph u(v) with a known sign orientation; the coarse cube fits
inside this cylinder. Its Hessian bound can be taken as

    M = 4 sqrt(d) (1+4d) / rho.

In fact implicit differentiation gives |grad u|≤2 sqrt(d), and in a
unit transverse direction w, u'' equals minus the signed-distance
Hessian applied to (w,u'(w)) twice, divided by ∂_i d. These yield M.
Using the local flat chart avoids derivatives of the interface curvature;
no fitted normal or guessed shape enters the algorithm.

## Quadratic prediction of each new height

On each chart start with the vertices of its transverse cube; the
tangential mesh side is s_0=2b. Set s_j=s_0 2^(-j) and
δ_j=M(d-1)s_j². At the initial vertices read labels along the vertical
segment by binary search, to height error ≤δ_0. Its cost is a finite
constant depending only on d since ell/δ_0 is dimension-dependent but
scale free. Given height approximations with maximum error δ_j on the
jth vertex grid, multilinear interpolation differs from u everywhere
by at most (3/2)δ_j. To see this, interpolate the true heights: a
multilinear convex combination uses weights of sum one and barycenter
v, so Taylor cancels the linear terms, and its quadratic remainder
is ≤(M/2)(d-1)s_j². The vertex errors add at most δ_j.

At every vertex on the next finer grid, including old vertices, first
predict the height by this interpolant. The true height lies in its
interval of radius 2δ_j clipped to [-ell,ell]. The ends have opposite
signs (the uncut ends strictly bracket, and physical chart ends are
already strict). At most three bisection steps reduce its width ≤4δ_j
to ≤δ_j/2; the midpoint now has error ≤δ_j/4=δ_{j+1}. If a tested
coordinate is exactly on the interface, either label retains the true
height in the closed bracket. This is boundedly many point reads per
vertex, with no extra precision logarithm at each refinement.

At terminal level choose δ_j of order rho ε with sufficiently small
dimension-only coefficient, using j=0 if it is already smaller.
In each marked coarse cube label using the interpolated graph except
its vertical uncertainty band of radius (3/2)δ_j. Assign this band
entirely low/high for lower/upper bracket respectively. Unmarked cubes
keep the original center phase. This is globally well-defined across
different chart axes, since each chart is used only on its own
original cube; boundary seams are immaterial. It gives pointwise
inclusions in the true high phase and all differences lie within
t=3δ_j of Γ, by moving vertically to the actual graph at the same
transverse coordinate. Sum vertex counts of geometrically growing
grids (d≥2) and multiply by the marked cube bound. Including the
coarse grid gives claimed query complexity, since
s_j≈sqrt(rho δ_j) with constants by d, and h_0≈rho.

## Convert the signed bands to conductivity

Put m=1-2t/rho and M_1=1+2t/rho. In true normal coordinates the map
(p,s)→(p,s+a (1-2|s|/rho)_+), |a|≤t,
maps the true phase to the signed offset a, with all singular values
between m and M_1, and is the identity outside the collar. This follows
from the normal derivative and tangential ratios
(1+(s+a cutoff)kappa_i)/(1+s kappa_i); |kappa_i|≤1/rho.
Pullback in the cell variational problem preserves the prescribed
affine loading up to a periodic correction, and bounds offset tensors
between (m^d/M_1²) K and (M_1^d/m²) K. The pointwise bracket sits between
the two true signed offsets, and monotonicity gives the two explicit
bracket tensors ratio ≤(M_1/m)^(d+2) in Loewner order.
Choosing t/rho sufficiently small proportional to ε proves the claim.
This transfer is the geometric principle in the fixed earlier
[signed-band result](https://github.com/SHIN09-git/microstructure-transport-limits/blob/9cefaee2f908d0b9000900ab181b9bfe9f9a0f4c/edge-transport/reach-transport-inverse.md).
Conservative constants in this note are for uniform proof, not an
efficiency demonstration in low resolution.

## Matching deterministic exponent for one scalar conductivity

Use the reference high slab 0<x_d<1/2 with eta=1/2, and consider a
smooth deformation of its upper face by nonnegative disjoint tangential
bumps of height a times one fixed smooth bump phi, supported in a ball of
radius r=C sqrt(rho a). Choose 0≤phi≤1 with positive integral; C
large enough gives uniform Hessian ≤1/(2rho) for every subset of bumps.
For small a put disjoint tangent supports on a grid of spacing at least
3r but at most 4r so their number N is comparable to r^(-(d-1)); the
total volume of all bumps is then c_d a with c_d bounded below uniformly
in a. More precisely each has volume a r^(d-1)∫phi, and the packing
gives N r^(d-1) bounded below. These are all valid examples of reach at
least rho. Indeed on the periodic upper graph a tangent-normal deviation
between two nearby lifted graph points is at most
||Hess u|| |v-v'|²/2 ≤|p-p'|²/(4rho), by the global periodic graph
Taylor bound. This keeps both tangent balls of radius rho strictly
clear of the same graph except at the given point. A putative alternate
nearest point at distance <rho would be strictly inside that tangent
ball. Points of the lower plane and any nonlocal torus lifts cannot
cause a closer collision: plane separation is ≥1/2-a>2rho, and
candidate nearest displacements would have length <2rho≤1/4 and use
the nearby lift. The lower interface is flat.

Run any deterministic method on the flat slab. If fewer than N/2 point
queries are made, at least N/2 bump supports in tangent space have no
queried coordinates. Insert all those bumps; the full transcript,
including stopping, is unchanged, but volume added is at least c a.
The mean normal flux of the original laminate under unit x_d load is
the constant j=(2/3)e_d. It remains an admissible dual field after the
edits, and the reciprocal coefficient drops from 2 to 1 on added
volume. Therefore K_new,dd-K_flat,dd≥(4/9)c a. The flat value is 2/3;
for a sufficiently large fixed multiple of ε, no interval of relative
width 1+ε can cover both. N is of order ε^(-(d-1)/2) at fixed rho.
The argument never assumes that a fit to shape error is automatically a
transport lower bound: the increase is certified by the old dual field.
