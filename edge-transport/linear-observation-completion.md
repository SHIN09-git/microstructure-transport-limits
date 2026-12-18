# Sharp directional completion for finite linear phase measurements

Research draft, mathematical continuum model only. On the unit periodic
torus in dimension at least two, take two known scalar conductivities
0<eta<1, normalized to eta and 1. Let Phi(x) be an m-vector of bounded
measurable real kernels. The data specify that ∫ Phi chi belongs to a
nonempty compact convex set B, where chi is the unknown binary phase
indicator; assume feasibility for densities. Exact observations are the
case B={b}, and a simultaneous error box also fits. The orientation e is
fixed. No minimum scale, reach or topology prior enters sharpness.

Write a_theta=eta+(1-eta)theta, r_theta=eta^(-1)-(eta^(-1)-1)theta
and h_theta=1/r_theta, with 0<=theta<=1. For f integrable, put

    F_B(f) = inf_y [ h_B(y) + ∫ (f-y·Phi)_+ ],
    h_B(y) = sup_{b ∈ B} y·b.

Then the closed smallest interval containing all directional binary
conductivities is

    L = sup_div J=0 [2e·mean J - eta^(-1)∫ |J|²
                        - (eta^(-1)-1) F_B(-|J|²)],
    U = inf_periodic u [eta∫ |e+grad u|²
                        + (1-eta) F_B(|e+grad u|²)].

This extends the finite regional-count case. A continuum of projection
data or nonlinear shape/structure descriptors is not a finite linear
measurement. Shape restrictions retain outer bounds only.

## Functional and relaxed bounds

For the interpretation F_B(f)=sup{∫f theta: ∫Phi theta ∈ B}, use
a free multiplier y on the equality ∫Phi theta=b and maximize jointly
over 0<=theta<=1 and b∈B. This is a compact convex set in the product
of the weak-* and Euclidean topologies. Apply Sion minimax to the
continuous affine pairing plus the linear objective. Maximizing in b
gives h_B(y), and maximizing pointwise in theta gives the positive part.
The infimum in y need not be attained.

As in the regional-count result, use periodic primal and complementary
energies and interchange inf/sup over theta and trial fields by the
same compactness and convexity argument. The resulting extrema are
inf_theta e·K(h_theta)e and sup_theta e·K(a_theta)e. The binary case
has h_theta=a_theta, so these are outer bounds. The substantive issue
is getting exact, not merely convergent, observed values from binary
recovery even when B is a singleton on the boundary of the feasible
observation set.

## Binary recovery at the exact observation vector

Fix one feasible theta and one smooth periodic potential or solenoidal
trial flux. Let M={0<theta<1}. If M is null there is nothing to recover.
Set V to the essential linear span of Phi on M (if Phi=0 there, no
correction of measurements will be necessary). Given an arbitrarily
small reserve measure, choose disjoint measurable E_i ⊂ M of positive
measures with total measure below the reserve, on which theta is
bounded away from both 0 and 1, and with integral vectors ∫_{E_i}Phi
forming a basis of V. Indeed choose independent points in the essential
range of Phi on M and disjoint small neighborhoods of those points such
that any choice from the closures remains independent. In each preimage
of positive measure, intersect with some {alpha<=theta<=1-alpha} of
positive measure and pass to a subset of arbitrarily small positive
measure by nonatomicity. Its average remains within the chosen
neighborhood's closed ball. Set E=union E_i. For V={0} take E empty.

Construct usual directional local laminates under frozen trial fields
on finitely many fine cubes with theta replaced by its cube mean. For
the lower endpoint laminate normal to the local gradient and use a
cut-off scalar corrector whose derivative is proportional to
h_theta/sigma-1. For the upper endpoint laminate tangent to local J
and add the divergence of a skew corrector proportional to
sigma/a_theta-1. The finitely many cube collars have arbitrarily small
total measure; their derivative terms multiplied by the layer period
are made uniformly bounded and negligible by sending the layer period
to zero after the collars are chosen. As in the regional calculation,
the frozen core energies recover h_theta in the primal and a_theta^(-1)
in the reciprocal objective. The resulting trial gradient or flux is
uniformly bounded by a constant depending only on eta and the chosen
smooth trial field; choose each layer period small enough relative to
the finitely many collar cutoffs. The raw phase chi_raw converges weak-*
to theta along a choice of decreasing cube scale and then decreasing
layer scale. For our needs this last assertion only requires convergence
against the finitely many functions below and follows from elementary
periodic averaging on each fixed cube and convergence of cube averages
in L¹.

Now on the original pure regions {theta=0} and {theta=1}, force
chi_raw to agree with theta. The size of this edit tends to zero:
use the indicators of these regions as weak-* tests for the raw labels.
Since our trial fields are bounded, the edit costs o(1) trial energy.
On M minus E keep the raw labels. The residual vector
d=∫_{M minus E} Phi(theta-chi_raw) tends to zero by the same convergence
and belongs exactly to V. On the reserve E allow a relaxed density
theta+Σ_i c_i 1_{E_i} where Σ_i c_i ∫_{E_i}Phi=d. Choose the raw layer
and cube scales small enough (after E is fixed) so that all |c_i|
are smaller than the slack on E. The correction realizes the desired
vector on E. Replace the corrected relaxed density on E by a binary
one with the same m integrals: on an atomless E, the compact convex
weak-* slice of [0,1] with those integrals has an extreme point; every
extreme point is binary since any positive-measure fractional subset
of common slack can be split into m+1 positive-measure subsets, whose
moment vectors have a nonzero linear dependence, giving a two-sided
perturbation. If V={0}, no reserve and no correction are needed.

Agreement on pure sets plus this last correction gives exact vector
equality with theta. Changing labels on E changes the tested energy by
at most C|E|, uniformly in the chosen sufficiently fine laminates. The
reserve size was arbitrary; if its linear system is poorly conditioned,
one only has to make the raw observation error still smaller, not enlarge
the reserve. Smooth trial fields approximate the relaxed primal/dual
optimizers at fixed eta. Taking near optimizers and then arbitrarily
small errors proves both sharp endpoints, and also shows every feasible
density's observation vector has a binary realization. No claim of a
joint tensor interval or specific finite mesh follows.

## One oblique Fourier coefficient can tighten both bounds

Take d=2, e=(1,0), and observe the high fraction p and the real coefficient
beta=∫ cos(2π(x+y)) chi>0. This is a real Fourier coefficient of the
registered phase map, not a two-point autocorrelation. Write A=eta+(1-eta)p,
H=1/[eta^(-1)-(eta^(-1)-1)p], and C=cos(2π(x+y)).
For every feasible density, the primal field (1,0)-t C(1,1) is
admissible. Since ∫ C²=1/2 and a_theta≤1, its energy is at most
A-2t(1-eta)beta+t². Optimize t to obtain
U≤A-(1-eta)² beta². For the lower bound use the solenoidal J=
H(1,0)+t C(1,-1). Its dual value is at least
H+2Ht(eta^(-1)-1)beta-eta^(-1)t². Optimize t to obtain
L≥H+H²(1-eta)² beta²/eta. Both improvements are strictly positive,
even though no individual spatial location or cut is determined. The
formula also yields a valid one-sided-noise improvement if beta is
known only to exceed a positive lower bound. The numerical lower and
upper improvements here are certified but not asserted sharp.

Methods provenance: Sion minimax, DOI 10.2140/pjm.1958.8.171. The local
harmonic/arithmetic rank-one recovery and atomless finite-moment
purification are classical tools. This note isolates the exact-observation
completion problem and the small-reserve argument; no priority claim.
