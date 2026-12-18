# The reach power in linear volume stability is optimal in d≥3

Research draft, periodic continuum. A smooth diaphragm with one small
aperture shows that the factor rho^(-d) in contrast-uniform linear
relative stability cannot be replaced by rho^(-alpha) for any
alpha<d, at least in dimensions d≥3. Along the paired sequence in
this note the two-sided reach has a common *guaranteed* rho comparable
to the aperture scale r. The phase mismatch can be made an arbitrarily
small fixed multiple of rho^d, yet the effective conductivity ratio
in the normal direction has limit strictly greater than one.
Constituent contrast varies with scale; for example take low
conductivity eta=r^d, high conductivity 1. Both effective normal
conductivities tend to zero. This is not a fixed-contrast obstruction,
fabrication result, or an assertion that the limiting capacity ratio
grows without bound.

## Geometry: one common wall, one ordered local change

On the unit cell with coordinates (x,y), centered x∈(-1/2,1/2),
let s=x/r and z=y/r near the aperture center. Fix L>0 and a smooth
nonnegative function zeta(t), zero for t≥0, strictly decreasing from
above 1 to 0 on a negative transition interval, with derivative
nonzero at its unique level 1. Take zeta>1 sufficiently far left
(e.g. constant 2 there). Choose two nearby fixed radii b_0<b_1 far
enough from zero that the hole includes a positive radius around z=0.
In scaled coordinates the low phase is the wall

    W_b = { s²/L² + zeta(|z|-b) ≤ 1 }.

Outside the bounded radial transition region this is exactly the slab
|s|≤L. This formula descends to the torus for small r because it is
constant in the radial variable near the transverse periodic seams.
The condition is automatically false near z=0, so the radial norm's
origin causes no interface singularity. The level surface is smooth:
s≠0 gives nonzero axial derivative; s=0 requires zeta=1 with nonzero
radial derivative. The aperture on s=0 is the open disk D_b centered
at z=0 with radius b+t_* where zeta(t_*)=1. Enlarging b reduces W_b
pointwise, strictly on a nonempty open region, and the symmetric
difference is contained in a fixed bounded scaled set.

For b in a compact short interval the interfaces have common reach at
least c r. In scaled lifts, low walls are two parallel flats at
separation 2L away from the bounded core, and a smooth regular level
set with gradient bounded away from zero and uniform Hessian in a fixed
neighborhood of the core. For any pair of sufficiently close scaled
interface points, Taylor along the connecting segment therefore bounds
the normal chord by C|p-q|². For farther points the same bound follows
from |n·(p-q)|≤|p-q| with enlarged C. At the torus seams use the local
flat lift; a candidate radius much smaller than r cannot encounter a
different periodic copy of the core or wall. Thus both tangent balls
of fixed scaled radius are clear, and any second nearest point within
that radius would lie in the open ball tangent at the first, impossible.
This also justifies choosing c uniformly in an interval of b.
The discrepancy is Delta_r=r^d |W_{b_0}△W_{b_1}| on the scaled
model since the difference is compact before pulling to the torus;
its coefficient tends to zero as b_1↓b_0 by dominated convergence.
For any positive smallness target imposed on Delta_r/rho^d, choose and
fix b_1 close enough to b_0 first.

## Insulating-wall limit and pore energy

For fixed r at eta=0, minimize the usual cell gradient energy over
the high domain only, with an affine-periodic potential in x.
Restricting such potentials to the high phase gives the same infimum
as minimizing over its intrinsic affine-periodic H¹ functions:
for fixed r the smooth boundary allows an H¹ extension (extend the
periodic correction and then add the affine load). This degenerate
energy is also the eta↓0 limit by monotonicity and testing any fixed
near-minimizing extension.

The high domain is invariant under x↦-x. Antisymmetrizing the affine
potential preserves the prescribed affine period and does not increase
energy. Its trace is zero on the central aperture and, by periodic
affinity and oddness, 1/2 on the entire x=1/2 section. Conversely any
half-cell potential of those traces extends by oddness and affine
periodicity. In the scaled half cell put R=1/(2r), and write U=1-2v
where v is the unit-load half-potential. Then

    K_{r,0;xx} = (r^(d-2)/2) Cap_{b,R},

where Cap_{b,R} minimizes ∫|grad U|² on
Ω_{b,R}=((0,R)×T_{2R}^{d-1}) minus W_b, at trace 1 on D_b and
0 on the top s=R, with all other boundaries natural. Here the
transverse torus has period 2R. Let Ω_b be the limiting half-space
above the pierced wall. At s>L it is the full transverse space,
and below s=L its high part lies in one fixed bounded neighborhood
of the aperture. Define Cap_b by the analogous infimum over functions
U with square-integrable gradient, U∈L^{2d/(d-2)}(Ω_b), and trace
1 on D_b. The L^p condition specifies decay at infinity.

Then Cap_{b,R} tends to Cap_b. For the lower limit truncate near
minimizers to [0,1]; the energies are bounded by a fixed compact test
equal to 1 near the aperture. On the full upper slab (L,R)×T_{2R}^{d-1},
the scale-invariant Sobolev–Poincaré estimate with zero top trace
bounds ||U||_{2d/(d-2)} by C||grad U||_2 uniformly in R for R≥2L.
This follows by rescaling to a unit-sized slab with side lengths in
compact positive ranges, using ordinary Sobolev and the top-boundary
Poincaré inequality. The lower part is bounded and the functions
are truncated. Local weak H¹ compactness where domains agree, including
near the interior of the aperture trace, yields an admissible limit
with no larger gradient energy by lower semicontinuity on exhaustive
compact subdomains. For the upper limit, truncate a finite-energy
candidate at large spatial radius M with a smooth cutoff equal to
one on the aperture. The cutoff-gradient cost tends to zero since
M^(-2)∫_{M≤|(s,z)|≤2M}|U|² is bounded by a constant times the
2/(2d/(d-2)) power of its L^{2d/(d-2)} integral on that annulus.
The truncated candidate fits inside sufficiently large periodic boxes.
Cap_b is attained by the same weak compactness for truncated minimizers:
on s>L use the half-space Sobolev bound for finite-gradient L^p
functions (even reflection across s=L), with the lower part bounded.
It is strictly positive, since zero energy would force a constant
on connected Ω_b, incompatible with both trace and integrability.

## Positive vanishing contrast and strict ratio gap

The insulating-wall value is a lower bound for any eta>0. For an upper
bound choose a compactly supported near-minimizer U on the scaled
infinite half-domain as above. In the high phase form its odd voltage
extension about zero and affine-periodic voltage near x=±1/2. Subtract
the global base voltage v_base(x)=(1/2) clip(x/(Lr),-1,1).
In scaled coordinates that difference is compactly supported on the
high phase: the only high portion of |s|≤L is the bounded pore region.
It is H¹ across the aperture because its traces agree there. Extend
its periodic correction to the full space within a fixed larger compact
scaled region using ordinary local smooth-boundary H¹ extension,
then symmetrize to preserve oddness. The extension energy after scaling
is O(r^(d-2)) for this fixed test. Away from that fixed scaled region
the base voltage charges at most C/r unweighted gradient energy in the
low phase. Thus the low-phase cost for the test is
O(eta/r)+O(eta r^(d-2)), which is o(r^(d-2)) whenever eta=o(r^(d-1)).
Together with the preceding limit and arbitrary compact near-minimizer,
this proves K_{r,eta;xx}/r^(d-2)→Cap_b/2.

Cap_{b_1}>Cap_{b_0}: restriction from the enlarged Ω onto the smaller
one respects the smaller aperture trace, so capacity cannot decrease.
If they were equal, the attained minimum on the larger Ω would have
zero gradient on the nonempty open added interior bounded above by the
old wall. Being harmonic in connected Ω, it would be globally constant
by unique continuation, impossible. Hence the paired ratio tends to
a fixed number >1. Set rho=c r, Delta_r=c' r^d with c'/c^d as small
as desired. For alpha<d, Delta_r/rho^alpha tends to zero. This
contradicts any multiplicative stability log-width O(Delta/rho^alpha)
with constant uniform in contrast and rho under such a smallness
condition. The mechanism is localized aperture resistance in an
otherwise extensive wall, not a global change of wall thickness.
