# Aperture transport crosses over to wall leakage at positive phase weights

Research draft, periodic continuum. In dimension d≥3 use the
[single-pore low-wall geometry](https://github.com/SHIN09-git/microstructure-transport-limits/blob/c6a5decd2c78174e17216f88303d05d560410bad/edge-transport/reach-power-sharpness.md);
in 3D one may also use the
[side-matched opaque cubic wall variants](https://github.com/SHIN09-git/microstructure-transport-limits/blob/38836caf3f91c0e1dfd5b93a4411dfc7baee9d08/edge-transport/cubic-matched-aperture.md).
Let the nominal wall half-thickness be Lr, high constituent 1,
low constituent eta. Fix the scaled aperture shape. The finite
positive-eta cell PDE has the following exact limiting crossover:

    eta / r^(d-1) → lambda∈[0,infinity)
      implies  K_xx / r^(d-2) → Cap_pore/2 + lambda/(2L).

Cap_pore is the half-space aperture capacity with trace 1 at the
pore, natural wall, and decay at infinity, defined in the earlier
proof. In the cubic variants the directional conductivity is
isotropic, so the same formula holds for every unit direction.
If eta/r^(d-1)→infinity (including fixed positive eta), the
aperture is negligible in leading relative response:

    K_xx / [1/(1-2Lr+2Lr/eta)] → 1.

Thus the two side-matched cubic profiles retain their small strict
relative gap at any fixed finite rescaled leakage lambda, although
diluted by the common contribution, and lose it in the regime of
dominant low-wall leakage. The theorem does not identify a specific
finite sample's crossover, give a fabrication specification, or
equate the fixed positive contrast regime with the asymptotic gap.

## Upper pore-plus-wall energy at finite rescaled leakage

Use an odd compact near-minimizing scaled pore voltage in the high
phase and the voltage ±1/2 in the far reservoirs. As in the
insulating limiting proof its squared gradient energy can be
made at most r^(d-2)(Cap_pore/2+delta), with arbitrary fixed
delta>0 for sufficiently small r. This test fits the one-wall
cell and also the cubic cell: near the aperture the other walls
are distant, and elsewhere the test is constant steadily in the
two reservoir regions. For explicit full-cell extension use
v_flat=(1/2) clip(x/(Lr),-1,1), with affine periodic continuation.
The high-phase difference from v_flat is supported in a fixed
compact scaled pore neighborhood, and may be extended into the
low phase inside a slightly larger scaled neighborhood with
gradient cost O(r^(d-2)) (smooth local Lipschitz extension and
odd symmetrization). The low-phase energy of v_flat is at most
eta/(2Lr), because its gradient is zero outside the x wall's
axial span and the entire span has volume 2Lr. The additional
localized squared energy and cross term with the base on the
low phase are O(eta r^(d-2)), by using the scaled support for
the base-gradient L² bound as well. Therefore after division
by r^(d-2) and passing delta→0 the limsup is the stated sum.

## Independent lower bound on leakage

Let v_r minimize the positive-eta full cell energy for normal
load. The phase and boundary symmetries allow oddness in x
(modulo affine period), so its top/bottom traces at x=±1/2
are ±1/2 for all transverse coordinates. In the cubic geometry
discard the transverse bands where either other wall or its
junction can occur, and in either geometry discard the pore's
projected scaled disk. The remaining good transverse coordinates
S_r have measure 1-o(1), and each corresponding x-column is
exactly the flat laminate: homogeneous high reservoirs outside
[-Lr,Lr] and the low wall inside. Rounding and the distant
other wall apertures affect none of those columns. Jensen or
Cauchy–Schwarz along their high portions gives

    ∫_{S_r} |v_r(Lr,y)-1/2|² dy ≤ C ∫_high |grad v_r|²,
    ∫_{S_r} |v_r(-Lr,y)+1/2|² dy ≤ C ∫_high |grad v_r|².

The upper bound just proved is O(r^(d-2)) when lambda is
finite, hence the right sides vanish. On the same columns,
vertical Cauchy–Schwarz through the low wall gives

    ∫_low eta |grad v_r|² ≥ eta/(2Lr)
                        ∫_{S_r} |v_r(Lr,y)-v_r(-Lr,y)|² dy
                      = eta/(2Lr) (1+o(1)).

Independently, its high energy is bounded below by the insulating
minimum, whose scaled limit is Cap_pore/2. These integrations
are over different phases, so adding does not double count.
The finite-lambda formula follows.

## Uniform simple bounds when leakage dominates

Write k_flat=(1-2Lr+2Lr/eta)^(-1), the normal conductivity of a
flat full slab laminate. Use the flux e_x times 1_{S_r}(y),
constant in x and supported on the good columns. It is
solenoidal in distributions despite the transverse cutoff,
because its only component is along x. With its scalar
multiple optimized in the complementary formula, the good
columns give K_xx≥|S_r| k_flat. The flat laminate potential
gives K_xx≤k_flat+C r^(d-2): only additions of high phase
inside the x wall can increase its trial energy, and they have
volume O(r^d) with flat trial gradient at most 1/(2Lr) there.
All other differences of phase from the flat laminate can
only decrease that trial, since beyond the wall the flat
conductivity is already 1. If eta/r^(d-1)→infinity, then
k_flat/r^(d-2)→infinity for d≥3. The sandwich proves the
claimed relative limit, including the disappearance of the
matched pair's ratio difference at fixed positive contrast
along this aperture-shrinking sequence.

## Explicit positive-eta schedules for small varying profile changes

For the smoothly rounded wall families above the common reach
is ≥c r and their interface area is uniformly O(1). For each
fixed r take the odd insulating high-phase minimizer V. By
the half-cell Dirichlet data and truncation it is bounded by
1/2 on the central cell. Reflect its periodic difference from
v_flat through the interface into the low phase, in a low
collar of thickness c' r using a smaller common reach bound,
then apply a cutoff to this difference and put zero difference
outside. This preserves an H¹ affine-periodic voltage that
agrees exactly with V in the high phase. The reflection's
Jacobian and derivative are bounded uniformly, and the
periodic difference is bounded; the cutoff has derivative
O(1/r) in volume O(r). The unweighted low-phase cost of this
test is at most C/r: the base cost is O(1/r), reflected
gradient cost is bounded by the original high energy plus the
same base cost, and cutoff cost is O(1/r). Consequently

    0 <= K_{r,eta;xx}-K_{r,0;xx} <= C eta/r

uniformly for small profile perturbation parameters in the
matched family. In particular when a shape gap has absolute
size c t r^(d-2), it remains a strict c' t r^(d-2)
difference for the explicit finite positive choice
eta≤c'' t r^(d-1) with a sufficiently small constant. This
uses only an upper energy cost for continuity, not a finite-r
closed formula for the whole pair or any experimental tolerance.
