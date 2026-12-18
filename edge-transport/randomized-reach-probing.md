# Randomized curvature-limited conductivity prediction in 2D and 3D

Research draft. Fix d∈{2,3}, m=d−1, a positive reach floor rho≤1/8
for a periodic C² high/low interface, and constituent conductivities
eta and 1 with fixed 0<eta<1. The unknown phase is read at chosen exact
coordinates with ideal binary labels. For any fixed normalized loading
e and constant confidence 0.9, estimating e·K e to relative accuracy
epsilon (equivalently a containing multiplicative interval) has
minimax point-query cost of order

    epsilon^(-2m/(m+4)) = epsilon^(-2/5) in 2D,
                           epsilon^(-2/3) in 3D.

The upper bound is for any fixed eta; the lower bound also applies at each fixed eta<1,
with constants allowed to depend on eta. Identical constituent
conductivities need no queries and are excluded.
Constants may depend on d,rho,eta. For general failure probability delta
the explicit upper bound has a factor O(1+log(1/delta)). Exact sampling
and reference PDE evaluation are typed separately: this is a point
query complexity theorem, not a time-to-solve or an equipment claim.
In particular the deterministic material bracket remains the rigorously
contrast-independent result. Use [the deterministic probing theorem](
https://github.com/SHIN09-git/microstructure-transport-limits/blob/b999613341211b991e45cfe9216148dac0769bf8/edge-transport/quadratic-reach-probing.md)
for its actual assumptions and construction.

## Computing a usable smooth reference from point labels

For a small geometric accuracy h, the deterministic reconstruction uses
O_{d,rho}(h^(-m/2)) queries and gives explicit phase envelopes agreeing
with the truth away from the signed tube of width h (rescale constants).
Uniformity in the true area follows from the normal tube volume bound
area≤C_d/rho. If the coarse interface candidate list is empty, solve the
constant phase directly. Otherwise take a measurable phase map between
the two envelopes, e.g. the interior of the explicit lower completion
up to cell boundaries, and let hat d be its signed distance (distance to
the set minus distance to its complement). Its boundary lies within h
of the true boundary. Each true interface point is at distance at most
2h from the estimated boundary, by the true normal endpoints ±2h and
the phase inclusions in neighborhoods of those endpoints. Where the
signs agree the two distance functions thus differ by at most 2h;
where signs disagree the sum of their unsigned distances is at most
4h. Hence ||hat d-d_true||_infinity≤4h. This conclusion only uses the
pointwise phase body sandwich; taking interiors does not alter the
bracket away from the band.

Convolve hat d periodically with a fixed smooth radial even mollifier
of radius ell∼sqrt(rho h), obtaining f. Its zero set Σ_0 gives a
computable smooth reference with the appropriate phase sign. In the
true radius-rho/4 tube, for h sufficiently small the true signed-distance
Hessian is bounded by C/rho even after enlarging by ell. Taylor and
mollifier symmetry give ||f-d_true||_infinity≤C h on that tube; convolution
derivatives and ||hat d-d_true||_infinity≤4h give

    |grad f-grad d_true|≤C(sqrt(h/rho)),
    |Hess f|≤C/rho.

There are no other zeros: globally |f-d_true|≤4h+ell, and outside the
tube this is less than rho/4. Along each true normal fiber the derivative
of f is bounded below, and f's zero lies in the O(h) band. The reference
has reach at least c rho: at nearby zero points p,q, Taylor gives
|n_0(p)·(q-p)|≤C/rho |q-p|², since the connecting segment lies in the
true tube and |grad f|≥1/2 there; for points at distance ≥c' rho the same
inequality follows from |n_0|=1 with enlarged C. In local torus lifts this
bounds both tangent balls away from every other zero, and excludes two
distinct nearest points within radius c rho. Its area and constant-scale
C^{1,alpha} chart bounds are uniform in h for any fixed alpha∈(0,1):
the Hessian and gradient bounds, and the positive reach, give a
fixed-radius cover by graphs with uniformly Lipschitz first derivatives.
A bounded number of patches by volume packing suffices at fixed rho.
The true surface is also a graph p+u(p)n_0(p) over Σ_0: on each reference
normal segment of length O(h), the true signed distance has derivative
bounded below, has opposite signs at the ends, and signs match outside
that band. The sign and transversality follow from the gradient comparison
above and the true Hessian in the same tube; nearest points are
parametrized uniquely by the reference reach. Implicit differentiation of
d_true(p+u n_0)=0 then gives

    |u|≤C h,             |grad_Σ u|≤C sqrt(h/rho).

Indeed the tangential component of grad d_true at p+u n_0 is
O(sqrt(h/rho)), while the graph derivative's coefficient along n_0
is bounded below; the reference shape operator remains O(1/rho).

## A localized shape linearization with an O(h^1.5) error

Write g_0 for the affine-plus-periodic cell gradient of the reference
and j_{0,n} for the reference normal current trace, common to the two
phases. Use the uniformly bounded piecewise gradient estimate for a
uniformly elliptic transmission problem with C^{1,alpha} interfaces
and piecewise constant coefficients. One primary source is
[Li and Vogelius, ARMA 153 (2000), 91–151](https://doi.org/10.1007/s002050000082),
whose local estimates apply to affine-plus-periodic solutions on torus
charts. Their geometric norms here are uniform in h by the fixed-radius
C^{1,alpha} chart bounds above, and the local H¹ sizes are controlled
by the energy bound with fixed eta. The contrast dependence of their
constants is not suppressed.

Take V(p+s n_0)=u(p) zeta(s/ell) n_0(p) in the reference tube, zero
outside it, where zeta is a smooth cutoff equal to one near zero and
supported in (-1,1); now ell∼sqrt(h) at fixed rho. Thus the periodic
phase map T=id+V taking reference to actual has
||DV||_infinity≤C sqrt(h) and support volume ≤C sqrt(h).
Its pullback coefficient is
A_T=sigma_0 det(DT) (DT)^(-1)(DT)^(-T).
The expansion around A_0=sigma_0 I is A_T=A_0+B+R with
B=sigma_0[(div V)I-DV-DV^T] and |R|≤C |DV|².
Uniform ellipticity, and completion of the square around the reference
minimizer, yield the error estimate

    | e·(K_actual-K_0)e - ∫ g_0·B g_0 |
      ≤ C ∫ |R||g_0|² + C ||(A_T-A_0)g_0||²_L²
      ≤ C h^(3/2).

For clarity the upper bound tests with g_0; for the lower bound vary
g_0 by an arbitrary periodic gradient q, use ∫A_0 g_0·q=0,
and absorb 2∫(A_T-A_0)g_0·q against the elliptic quadratic in q.
Uniform boundedness of g_0 and the support volume give the final
power. The phase-preserving map is invertible for small h and fixes
the normal-collar ends, and its displacement is periodic so prescribed
mean load is unchanged.

Within each homogeneous phase the stress matrix
sigma_0(|g_0|² I-2g_0⊗g_0) is divergence free by harmonicity. Integrating
against DV yields the jump of its normal traction dotted with
V=u n_0. The tangential gradient trace is common and normal flux is
continuous, so the directional first-order formula is

    e·K_actual e = e·K_0 e + ∫_{Σ_0} W(p) u(p) dS + O(h^(3/2)),
    W = (1-eta)|g_{0,t}|² + (eta^(-1)-1) |j_{0,n}|².

This use of integration by parts only needs bounded phase traces; one
may integrate on smooth offsets inside each phase and pass to the
boundary by the piecewise gradient regularity. Positive u expands
the high phase; the displayed sign agrees with monotonicity.
The entire conductance correction is not inferred from unsigned
boundary distance.

## Upper query count by one unbiased read per sampled surface point

Choose p uniformly on the computed reference surface and t uniformly
on [-C h,C h], independent. The actual high-phase label Y at p+t n_0
equals 1_{t<u(p)} except on null ties; there is exactly one graph
crossing. The bounded random variable

    X = area(Σ_0) W(p) C h (2Y-1)

has expectation ∫ W u and magnitude O(h). Thus n independent reads
give additive error O(h sqrt(log(2/delta)/n)) by Hoeffding. With n
of order h^(-m/2) log(2/delta), combined bias and stochastic error
are O(h^(1+m/4)) because m≤2. The initial deterministic reads take
O(h^(-m/2)); set h proportional to epsilon^(4/(m+4)) with constants
small enough, and use K≥eta to convert additive into relative accuracy
or a guaranteed-width interval on the success event. Uniform sampling
on the computed reference, its PDE solve and evaluation of W are not
new phase-oracle reads. Their numerical costs/required precision are
not bounded here.

## Matching randomized lower at fixed nonzero contrast

Start from the half-volume slab with normal the last coordinate axis.
For e=(e_t,e_n), put H=2eta/(1+eta) and A=(1+eta)/2. Its scalar
conductivity in this load is k_0=A|e_t|²+H|e_n|² and its upper-plane
shape weight W=(1-eta)|e_t|²+(eta^(-1)-1)H²|e_n|² is a strictly
positive constant for any unit load. In the normal load at eta=1/2,
H=2/3 and W=4/9. On a tangential grid with spacing 4r place
N∼r^(-m) disjoint nonnegative bumps of height a=gamma r², each
a phi((x-x_i)/r), where phi is one fixed smooth nonnegative bump
of positive integral and gamma is a small constant. Independently
enable bumps by fair bits. Choose gamma so the global graph Hessian
is at most 1/(2rho). The tangent-ball argument in the deterministic
lower bound, plus separation from the other plane, gives reach≥rho.
Use the *known flat reference* and a normalized collar of width r
for the same perturbation estimate instead of ell above; the
displacement derivative is O(a/r), support volume O(r), and g_0 is
explicit. For every bit vector we therefore have

    e·K e = k_0 + b · (# enabled bumps) + R,
    b = W a r^m ∫phi,       |R|≤C a²/r.

All constants here can be fixed uniformly for each fixed eta and the specified bump shape. The relative ratio
|R|/(b sqrt(N)) ≤ C' gamma r^(1-m/2) is arbitrarily small when
gamma is small (m≤2). This control beats the width of the remaining
random fluctuations, rather than merely ensuring small absolute error.

Even strengthen the label oracle so querying a point with tangential
coordinate in a bump support discloses that entire bit. It can
disclose at most one. For any fixed algorithm seed, condition on all
its query outputs; with fewer than N/2 reads at least N/2 bits remain
independent fair bits (an adaptive decision tree conditions only on
the exposed coordinates). Their count is binomial with maximum
single-value probability ≤C/sqrt(N). A successful interval of
relative width 1+epsilon must also have additive width ≤epsilon, since
its lower endpoint on success is at most e·K e≤1. Therefore the
number of conditional binomial values compatible with success is at
most 1+(epsilon+2 max|R|)/b. For sufficiently small constants choose
epsilon≤c b sqrt(N), ensuring success probability averaged over bits
is <1/2 for large N, even after averaging over seeds. This contradicts
uniform success probability 0.9. Take r along the grid sequence with
epsilon proportional to r^(2+m/2); adjacent scales have ratios tending
to one, giving the claimed lower power for all sufficiently small
epsilon. The argument bounds genuine conductivity estimation with
fixed contrast, not merely shape recovery. No corresponding optimal
claim in d≥4 is made: there the stated quadratic perturbation
remainder is larger than the desired fluctuation scale.
