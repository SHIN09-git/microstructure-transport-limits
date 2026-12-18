# Exact three-point matched smooth media with different conductivity

Research draft, periodic continuum. There are smooth binary graph
slabs with identical complete phase word laws at every tuple of
up to three real offsets, identical volume, oriented interface
normal-area measures and continuum coordinate cut areas, yet different
tangential conductivity. A common fixed, sufficiently weak but strictly
nonzero contrast works along a sequence of shrinking local protrusions;
there is no large-gap or high-contrast assertion. In the 3D extrusion
both phases are connected and wind tangentially in two directions,
not in the normal direction, and the two normal cuts are empty.
The first unmatched effective weak-contrast coefficient is the
fourth. The construction and the fourth response sign use an exact
cyclic certificate and rigorous analytic error margins, not
finite-difference fits or a fourth-word sampling claim.

## Three-point geometry

In Z/24 take
A={2,4,12,13,15,17,18,19,20,21,22,23} and
B={1,6,12,14,15,16,17,19,20,21,22,23}.
These are one-from-each-antipodal-pair masks, with equal ordered
difference counts. For a centered ±1 label, adding 12 flips
the sign, so every triple product averages to zero. Pair counts
therefore determine the complete three-label law of these masks
by expansion into centered moments. The finite checker verifies
the triple deck exactly at all 24² offsets. These sets are
found by finite search; for context on cyclic three-deck
nonuniqueness see
[Keleti and Kolountzakis, On the determination of sets by their
triple correlation in finite cyclic groups](https://arxiv.org/abs/math/0603415).
The result here is transport separation, not cyclic nonuniqueness itself.

On the unit (normal s, tangent y) torus start from one flat slab.
Add identical smooth nonnegative protrusions centered at y=i/24,
on its upper face, with tangential width h, height t=gamma h²
and mass mu=t h∫psi in the 2D section (or per unit third-coordinate
length in 3D). Keep all supports disjoint. One may lower the original
flat face by the common added volume to fix the phase fraction.
The resulting indicator is a baseline y-invariant slab plus disjoint
translations of one protrusion indicator. For products of at most
three phase values at arbitrary *real* offsets (not grid offsets),
expand into baseline and protrusion terms. Integrals over the
uniform origin depend on a tuple of protrusion centers only through
its cyclic relative positions, because the baseline is invariant
under these simultaneous tangent translations. Identical cyclic
decks therefore imply identical phase product moments of orders
one through three, hence identical binary word laws. This remains
true across the torus seam. The normal-area measure and tangential
cuts match by the common bump profiles and extrema, as in the direct slice proof below; a common reach floor follows from
t=O(h²), a fixed slab gap and the graph Taylor normal-chord bound.
To be explicit, the high y cut and low y cut occur at trough and
peak respectively, attaining the transverse straight-loop
projection lower bounds; the z cuts of the extrusion are phase
volumes, and no axial s winding exists. These arguments do not
require A or B to be weighted toward the same position.

## Weak contrast and its distinct-four-centers reduction

Let local conductivity be 1+delta chi with delta>0 small, and load
e_y. Work on the 2D cross-section; the invariant third dimension
does not affect its solution (translation average). For the reference
homogeneous medium, let P be the L² orthogonal projector onto
zero-mean periodic gradients. Expanding the cell equation yields
energy 1+delta <chi> - delta² M_2 + delta³ M_3 - delta⁴ M_4 + ...
where M_4=<chi e_y,P chi P chi P chi e_y> and similarly
for M_j with j multiplicative phase factors. Operator norms
give convergence for |delta|<1. Orders through three are equal
between samples by their word laws: regularize P by an admissible
translation-invariant smooth Fourier cutoff, use these matched
joint product moments, and pass to strong operator limits.
In M_4, expand each chi into flat plus protrusions. Terms using
at most three distinct protrusion centers, including all terms
with a baseline factor, match by the same cyclic deck and
translation argument. This is justified with regularized kernels
first. With four distinct protrusions the projection kernels
are evaluated off the diagonal, and passage to their smooth
off-source values is valid. At fixed distinct center differences,
divide by mu^4 and shrink h to obtain the sum of chains of three
off-source kernels between four distinct ordered centers.

At s=0 and y≠0 the off-diagonal kernel entries vanish by s
reflection. Its yy entry, with q_0=exp(-2pi), is

    P_yy(0,y) = -(pi/2) csc²(pi y)
               + 4pi Σ_{n≥1} n q_0^n cos(2pi n y)/(1-q_0^n).

For a derivation sum the s Fourier modes at fixed nonzero
y-frequency n; the periodic one-dimensional resolvent gives
pi|n| cosh(pi|n|(1-2|s|))/sinh(pi|n|). The exponentially
decaying correction near s=0 converges uniformly; the leading
Abel sum in y is the displayed csc² term away from y=0.
Thus the normalized negative yy kernel lies between
(1-eps) f(y) and (1+eps) f(y), f=csc²(pi y)≥1,
eps=8 q/(1-q)^3 with q=1/530>q_0.
For each set S define its ordered four-distinct chain value
T_S=Σ f((i-j)/24) f((j-k)/24) f((k-l)/24).
Certified rational sine enclosures give

    10596628 < T_A < 10596629,
     9636362 < T_B <  9636363,

and (1-eps)^3 10596628 > (1+eps)^3 9636363.
The checker derives these without relying on rounded sine values.
Thus the normalized chain at the *actual* torus kernel is
strictly larger for A. Since three negative yy factors are
multiplied, the distinct-center contribution to M_4(A)-M_4(B)
has a nonzero negative limit after normalization by mu^4.
This proves a genuine fourth contrast coefficient difference.

## A fixed contrast works, not only an order-of-limits Taylor coefficient

Use the common flat slab conductivity sigma_0=1+delta chi_0 as
baseline. Its tangential cell field is exactly e_y.
Let T_delta=R grad L_0^(-1) grad^* R^* on the direct sum of
the protrusion L² vector fields, where L_0 is the flat-baseline
elliptic operator, R restricts to the protrusions,
and grad^*=-div. This operator is positive with norm ≤1
for delta≥0. Write T_delta=D_delta+O_delta, its block diagonal
and off-diagonal parts. The diagonal blocks are all the
same after translation. Restricted corrector elimination
or completing the cell quadratic gives the exact increment

    k-k_flat = delta < e_P, (I+delta T_delta)^(-1) e_P >,

with e_P the baseline e_y on every protrusion. For example the
direct term is delta||e_P||² and the reduction is
delta² <e_P,T_delta(I+delta T_delta)^(-1)e_P>, yielding
the displayed expression. Let Q_delta=(I+delta D_delta)^(-1).
The inverse expansion in the off-diagonal part is
Q_delta-δ Q_delta O_delta Q_delta
+δ² Q_delta O_delta Q_delta O_delta Q_delta - ... .
The terms of degree zero, one and two in O_delta, and paths
of degree three with a repeated center, all match by the
three-deck. Each off-diagonal block has operator norm O(mu),
uniformly for small delta. In addition,
the corresponding off-diagonal block difference
T_delta-T_0 has norm o_{delta→0}(mu), uniformly in h.
Here is why these scale factors hold despite singular diagonal
kernels. Around each center choose fixed disjoint neighborhoods.
A source in the other neighborhood gives a locally homogeneous
flat-interface solution, whose piecewise gradient sup and Hölder
norm are bounded by its local L² gradient norm (uniform ellipticity
and the fixed geometry). Restricting to a protrusion of mass mu
therefore yields a factor sqrt(mu). Use symmetry and the same
estimate on the adjoint in the source neighborhood to obtain the
second factor. For the small-delta block difference first use
the global operator bound ||T_delta-T_0||<=C delta before either
restriction. Uniform local piecewise Hölder bounds for both fields
convert small local L² difference to small sup difference on a
smaller neighborhood (on each phase separately). This gives
o(1)sqrt(mu) with one restriction. Take the adjoint, and apply the
same interpolation in a smaller neighborhood of the other center:
the individual local gradient L² and Hölder bounds now already
carry a factor sqrt(mu) by the adjoint localization argument.
Restricting again proves the stated o(1)mu bound. These estimates
may be made before applying R, on nested fixed neighborhoods with
disjoint supports; standard flat transmission estimates, e.g.
[Li–Vogelius](https://doi.org/10.1007/s002050000082), apply uniformly
since 1<=sigma_0<=1+delta_0 and the flat interfaces stay separated.

Since Q_delta=I+O(delta), the normalized distinct-four-center
degree-three block coefficient differs from the delta=0 one
by o_{delta→0}(1), uniformly for small h. The delta=0 off-diagonal
kernels converge to the point evaluations above at rate o_{h→0}(1)
after normalizing each block by mu. Terms of degree four and above
in the off-diagonal resolvent contribute at most O(delta^5 mu^5)
to the energy: the left and right vectors have squared norm
N mu, and each off-diagonal factor has norm O(mu) with N=12 fixed.
Therefore choose one fixed delta>0 sufficiently small, then h
sufficiently small. The difference has magnitude at least
c delta^4 mu^4 and fixed sign, inherited from the distinct-four
chain. This is a fixed-contrast small-gap continuum construction
with exact complete three-point phase matching, not a
claimed uniform finite signal across all contrasts.
