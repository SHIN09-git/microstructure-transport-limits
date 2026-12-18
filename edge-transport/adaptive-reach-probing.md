# Adaptive phase queries give registered-reference-free conductivity brackets

Research draft. The assumptions are an ideal point-label oracle and a
known lower bound rho>0 for the reach of the actual two-sided C² periodic
phase interface in dimension d>=2. Conductivities are eta and 1 with
any fixed 0<eta<1. There is no known registered reference shape,
no guessed topology, and no full image acquisition. Normalize the
period to one, take rho≤1/4, and use torus distances. The guarantee is
a certificate for the effective model tensor, not for instrumentation.
A known reach floor is a substantive geometric prior; the reads do not
certify it. Refer to the fixed earlier [signed-band transport result](
https://github.com/SHIN09-git/microstructure-transport-limits/blob/9cefaee2f908d0b9000900ab181b9bfe9f9a0f4c/edge-transport/reach-transport-inverse.md)
for a sharper 3D version of the geometric transfer; below the
geometry-to-transport implication is proved directly for this protocol.

For all dyadic h≤h_0 with h_0 the largest dyadic mesh size at most
rho/(64 sqrt(d)), the algorithm builds explicit lower/upper pure-phase
completions H^-_h,H^+_h. It uses at most

    C_d [rho^(-d) + surface_area(Γ) h^(1-d)]

exact binary queries. With q=sqrt(d) h and t=11q, set
m=1-2t/rho and M=1+2t/rho. The all-direction guarantee is

    K(H^-_h) <= K(H) <= K(H^+_h) <= (M/m)^(d+2) K(H^-_h)

in Loewner order. Consequently a relative factor 1+ε for 0<ε≤1
needs h of order rho ε (constants by dimension), giving a surface-order
rather than volume-order sampling cost. The factor is independent
of constituent contrast. Computing the deterministic effective tensors
for the two explicit bracket geometries is separate from query
complexity, and can itself be bracketed by validated variational
solves if numerical answers are needed.

## Sampling and exact classification

Use periodic dyadic cubes with center labels. At level j let h_j be the
side, q_j=sqrt(d) h_j, and C_j the set of queried cube centers having
some queried opposite-label center at distance ≤5 q_j. Initially all
centers are queried. At each intermediate level split only queried
cubes whose centers are within 5 q_j of C_j; retain the remaining cubes
with their center labels. Query all children and iterate. At the final
level mark these same near-candidate cubes unresolved instead of
splitting. Lower/upper completions assign all unresolved cubes low/high
respectively; all other cubes retain their recorded labels.

Write Γ=∂H. Inductively all level j centers at distance ≤3q_j from
Γ have been queried. To prove the relevant candidate coverage from
this invariant, at any x∈Γ move ±2q_j along the two normal rays. Reach
gives signed distances ±2q_j. The closest level j centers are within
q_j/2 of those points, so they have opposite pure labels, both within
(5/2)q_j of x, and pair distance ≤5q_j. Thus Γ is within (5/2)q_j of
C_j. Conversely every candidate is within 5q_j of Γ because the shortest
path to its opposite label meets the boundary. This remains true even
when a queried center lies exactly on Γ under either label convention.
Now a level j+1 center at distance ≤3q_{j+1} has parent center within
q_j/4 of it, so the parent lies at distance ≤(7/4)q_j of Γ, was
queried by invariant, and is within (17/4)q_j of C_j, hence split.
Also any cube meeting Γ has center within q_j/2 of Γ, hence within
3q_j of C_j, and is never prematurely classified. The interface-free
case has constant phase on the torus, arbitrary samples all agree, no
candidate exists, and the result is exact. Outermost normal distances
used are <rho and geodesic distances are below the injectivity radius
whenever local normal comparisons are needed.

A marked level j cube has center within 5q_j of C_j, hence within 10q_j
of Γ; every point in it is within (21/2)q_j. Thus the final bracket
agrees with H outside the tube of radius t=11q. It is computed without
knowing Γ. At level j+1 all queried cubes are in marked parents, so the
volume of their union is at most the measure of the (21/2)q_j tube.
The normal chart has Jacobian bounded by (1+s/rho)^(d-1) for absolute
distance at most s ≤ (21/2)sqrt(d) h_0. Consequently this measure
is ≤C_d surface_area(Γ) h_j. Divide by h_{j+1}^d and sum the geometric
progression (d≥2); the initial full grid costs O_d(rho^-d).

## Model transfer

Let s be signed normal distance positive out of the high phase and
chi=(1-2|s|/rho)_+. For |a|≤t the map in normal coordinates
(p,s) ↦ (p,s+a chi(s)), identity outside the tube, maps H onto H_a,
its parallel offset. It is a periodic Lipschitz invertible deformation:
normal derivative is in [1-2t/rho,1+2t/rho], and tangential singular
values 1+a chi(s)kappa_i/(1+s kappa_i) also lie there since
|kappa_i|≤1/rho and chi is supported inside the radius-rho/2 collar.
Its displacement is periodic, so pullback leaves the affine load
unchanged modulo a periodic correction. The singular bounds and
Jacobian bound give

    (m^d/M²) K(H) <= K(H_a) <= (M^d/m²) K(H).

The found bracket has
H_{-t} ⊂ H^-_h ⊂ H ⊂ H^+_h ⊂ H_{+t} modulo measure-zero boundaries.
Scalar monotonicity and the two geometric maps prove the asserted
all-direction comparison. For large h the factor is conservative;
it tends to one uniformly in eta as h/rho tends to zero.

## Independent label errors

If repeats at every queried point have conditionally independent binary
errors of probabilities at most 1/2-g given the chosen point and past,
take an odd number R satisfying exp(-2R g²) ≤ delta/N, where N is a
deterministic bound on the total number of candidate grid centers from
level 0 through the final requested level (e.g. the sum of full grid
counts). A conditional Hoeffding/union argument, or a stopped
supermartingale bound for this conditional bias formulation, makes all
majorities correct with probability at least 1-delta. Applying the
analysis on that event retains the noiseless query bound multiplied by R.
If one wants the same order pathwise without conditioning on success,
a known upper bound on surface area permits a corresponding deterministic
query cap, declaring no certificate on an overrun. This concerns random
independent reads or uniformly conditionally biased reads, not persistent
or spatially correlated errors, mislabeled coordinates, or physical proof
of the reach prior.

Offline calibration: for a periodic half-width slab in d=2 (reach 1/4)
with unknown placement to the algorithm, a center-read simulation on
dyadic meshes 512 through 16384 per axis uses 1.4221192% as many
cumulative logical reads as the finest complete image. The lower/upper
completions have exact high fractions 2041/4096 and 2055/4096.
Their slab tensors have a worst-direction interval ratio below 1.007
at eta=10^(-6), checked in rational arithmetic. This is a favorable
synthetic example, not a universal percentage, equipment test,
physical specimen or a substitute for the reach theorem.
