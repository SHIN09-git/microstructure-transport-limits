# Optimal linear relative transport stability from small volume mismatch

Research draft; no experiment or manufacturing guarantee. In dimension
d≥2 on the flat unit periodic cell, consider two positively conducting
binary structures X,Y with common phase conductivities eta and 1,
0<eta≤1. Each embedded two-sided C² interface has reach at least
rho∈(0,1/8]. After aligning any chosen translation let
Delta=|X△Y|. There exist dimension-only positive c_d,C_d such that

    Delta ≤ c_d rho^d   implies
    exp(-C_d Delta/rho^d) K_X <= K_Y <= exp(C_d Delta/rho^d) K_X

in Loewner order, uniformly in eta. If desired minimize Delta over
translations, since effective tensors translate invariantly. The
linear power is optimal even at fixed rho and fixed nonzero contrast.
The smallness/geometry premises are substantive. An arbitrary
volume-small rough alteration with no reach prior is not covered.

This strengthens the square-root transport estimate in the fixed
[rolling-ball signed-band work](https://github.com/SHIN09-git/microstructure-transport-limits/blob/9cefaee2f908d0b9000900ab181b9bfe9f9a0f4c/edge-transport/reach-transport-inverse.md).
The former square-root *geometric* distance can still be sharp:
avoiding its use as the final transport error is essential. We use the
[contrast-uniform transmission estimate](https://github.com/SHIN09-git/microstructure-transport-limits/blob/d5f60c30c7bf02e5c16a97fcba1ebf4c4c65b3f2/edge-transport/contrast-uniform-randomized.md)
in its normalized local, weighted form, and prove the new comparison
below.

## Signed closeness is only a graph-construction step

Let R be a sufficiently large dimension-only constant times
Delta^(1/d). Each interface is within R of the other: if a point of
one interface were farther than R from the other, the ball of radius R
about it would meet no other interface and have one other phase.
The first interface has tangent balls of both labels with radius
rho. The R-scale subball on the opposite-label side inside the
local ball would give discrepancy ≥c R^d, a contradiction when
R<rho. More explicitly the ball at distance R/2 along that normal
with radius R/4 lies inside both larger balls, and the local flat
torus lifts are valid. Likewise whenever both interface distances
are >R, opposite phase labels would force an entire ball of radius
R to disagree. The unsigned distance functions differ by at most
R from Hausdorff closeness. This proves global signed-distance
closeness |d_X-d_Y|≤3R, fixing d positive outside the high phase.
If one interface is empty but the other is nonempty, use the rolling
ball argument to contradict smallness; if both are empty small
mismatch forces equality.

On a fixed collar of Γ_X of width c rho, both signed-distance Hessians
have norm ≤C/rho by the normal-tube formula. Comparing directional
central differences of the two signed-distance functions at a step of
order sqrt(R rho), within a slightly thicker collar, gives
|grad d_X-grad d_Y|≤C sqrt(R/rho) there. The signed normals are close,
not just their unoriented lines. Choose c_d small enough that all of
these angle errors are small. This crude smallness argument carries
no transport rate; the sharper distance bound of the cited previous
work is unnecessary.

## Use a smooth transverse flow rather than derivatives of curvature

Convolve d_X with a smooth even kernel at scale lambda rho for a
fixed small dimension-only lambda, and let N be its gradient. In
the collar N stays close to grad d_X and the scaled derivative bounds
|N|≤2, |DN|≤C/rho and |D²N|≤C/rho² follow from the distance Hessian
and convolution; only the local tube is used. Write Φ_s for the
ambient flow of N and F(p,s)=Φ_s(p), with p∈Γ_X and |s|<tau=c rho.
The flow increases d_X with derivative bounded below. It parametrizes
an open collar containing a smaller signed tube: through any
point in the smaller tube the trajectory hits d_X=0 at exactly one
time in the allowed window, because d_X varies strictly monotonically.
Flow uniqueness gives injectivity, and its Jacobian with respect to
dS(p) ds is N(p)·n_X(p) times the usual bounded flow determinant.
It is bounded above and below in these variables by dimension-only
constants. The flow and inverse coordinate metric bounds on the
short collar are likewise uniform after scaling by rho.

On this collar grad d_Y·N is bounded below. Consequently Y is a
single graph F(p,u(p)) with |u|≤C R, and labels match outside the
collar. Differentiating d_Y(F(p,u(p)))=0 along reference tangents
shows |grad_Γ u|≤C sqrt(R/rho). In this differentiation
D_pΦ_u differs from identity by O(|u|/rho), and grad d_Y differs
from grad d_X(p) by the angle bound plus O(|u|/rho).
Differentiating once more along a unit-speed reference geodesic
gives ||Hess_Γ u||≤C/rho: the ambient geodesic acceleration is
bounded by the reference curvature; the flow derivatives on the
scaled collar are uniformly controlled, the signed-distance Hessian
is ≤C/rho and its derivative along the flow is bounded below.
No derivative of the reference curvature is used. In particular
for every closed reference component, summing the integration
by parts identity over components gives

    ∫_Γ |grad_Γ u|² = -∫_Γ u Δ_Γ u
                     ≤ (C/rho) ∫_Γ |u|.

The changed volume is comparable to ∫_Γ |u| with dimension-only
constants, by integrating the interval between 0 and u on each flow
line against the bounded Jacobian. This is a signed graph but its
changed volume counts both expansion and shrinkage positively.

## Weighted perturbation and linear estimate

Choose a smooth cutoff zeta(s) equal to one near zero, vanishing
at the two collar ends, with |zeta'|≤C/rho. Define T(F(p,s))=
F(p,s+zeta(s)u(p)), identity outside. It is a periodic phase map
from X to Y and invertible, as the shifted coordinate is increasing
when R/rho is small. With V=T-id, standard differentiation in these
flow coordinates gives

    |DV(F(p,s))|≤C (|u(p)|/rho + |grad_Γ u(p)|),
    sup |DV|≤C sqrt(R/rho),
    ∫ |DV|² ≤ C rho ∫_Γ (|u|²/rho²+|grad_Γ u|²)
              ≤ C Delta.

For the first estimate, the tangential derivative of F at the two
nearby s values differs by O(|u|/rho) by the flow derivative equation,
the longitudinal derivative differs by O(|u|/rho), and the
additional gradient of the shift is controlled by the cutoff and
grad_Γ u. Compose with the bounded inverse coordinate metric.
The last line uses |u|≤C rho and the surface integration by parts.
Thus the squared deformation cost is of first order in changed
volume even though its supremum need not be.

For one unit load, let g_X be the reference cell field and k_X its
energy. Reach gives uniformly scaled C^{1,1} graph charts of radius
c rho (single sheet, curvature ≤1/rho, by the tubular projection
property). The weighted local estimate bounds
sigma_X |g_X|² pointwise by C rho^(-d) k_X, including one-sided
traces. Here the explicit rho^(-d) comes from scaling the local
gradient L² estimate on radius c rho to fixed size; the scaled
geometry and coefficients in the reflected system are uniform.
In the cell-energy pullback, the first variation is
∫ sigma_X (|g_X|² I-2g_X⊗g_X):DV.
The remainder in the effective energy is bounded by
C∫sigma_X |g_X|² |DV|² via using the reference potential for the
upper estimate and completing the weighted quadratic for the lower
estimate. This is the same geometric expansion as in the weighted
transmission note; it needs only ||DV||∞ small and has no
eta-dependent constant. The remainder is therefore ≤C rho^(-d) k_X Delta.

The stress in the first variation is divergence-free within each
phase. Its interface traction jump pairs only with normal
displacement: common tangential gradient and normal current cancel the
tangential stress jump. The normal weight is
(1-eta)|g_t|² + (eta^(-1)-1) j_n², bounded by
C rho^(-d)k_X by using the high-side tangential trace and the
low-side current trace. On Γ_X, |V|≤C|u|, so the linear term is
also ≤C rho^(-d)k_X Delta. We obtain
|k_Y-k_X|≤C k_X Delta/rho^d, uniformly over directions and contrast.
For Delta small enough the claimed exponential inequalities follow
from 1±C times the normalized small discrepancy. The variational
comparison maps phases, and not just their unlabeled interfaces.

## Exponent and limitations

At fixed rho≤1/8 use flat slabs of high fractions 1/2 and 1/2+Delta,
changing just one face and eta=1/2 (or any other fixed eta<1).
Both interfaces retain reach≥rho. The conductivity along a tangential
direction is exactly the arithmetic mean, with nonzero derivative
1-eta in Delta, proving that o(Delta) is false at fixed rho and
contrast. This does not prove that rho^(-d) is best. The result
does not imply stability from a small discrepancy of eight-point
statistics, nor from a few imperfect phase readouts. If a separate
procedure certifies small aligned phase volume discrepancy, this
result converts that certificate to a tensor bound; it does not
supply the data or the reach certificate.
