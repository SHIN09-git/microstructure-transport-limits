# Point-contact resistance with power-law drag: why the quadratic case is logarithmic

Author-checked fixed-flux continuum result, not independent peer review or an inertial-flow validation. The cubic dissipation exponent is motivated by the quadratic velocity drag in the [Darcy–Forchheimer law](https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/darcyforchheimer-gravity-currents-in-porous-media/2EC7B8DBE1EB871C9B68A7FC9522EEE5). Here there is one pure power term, no advective inertia or additional linear-plus-quadratic drag model. The p=2 case is the [linear Brinkman checkerboard](https://github.com/SHIN09-git/microstructure-transport-limits/blob/c4a76125a2bcd8dc1ac05a82dbadc5a95276dbfb/logarithmic-brinkman-checkerboard/README.md).

On the planar unit checkerboard penalize velocity in the two opposite odd squares E. At fixed mean e_x define the dissipation minimum

    F_(α,p) = inf_u [∫ |D²u|² + α∫_E |∇u|^p],

where u is affine-periodic with increments (0,1) and v=(u_y,−u_x). Then the same geometry exhibits three distinct laws:

* For 1<p<2, F_(α,p) ∼ 2^(2−q) G_p α^(2/(4−p)), where q=4/(4−p) and G_p is the positive finite corner capacity defined below.
* For p=2, F_(α,2) ∼ (π/2) α/log α.
* For p>2, F_(α,p) ∼ α Q_p for a strictly positive two-square p-Dirichlet capacity Q_p with matching vertex values.

These are fixed-flux energy laws, not a linear permeability tensor for p≠2.

## Subquadratic pure drag

Let G_p be the infimum of ∫_(R²)|D²U|² +∫_(E∞)|∇U|^p, where E∞ is a pair of opposite π/2 sectors and the angular means of U in these sectors tend to +1/2 and −1/2 at infinity. Use U∈H²_loc with finite displayed energy. Finite p-energy for p<2 gives well-defined limiting angular means: radial Hölder between radii R and S≥R bounds their change by C R^((p−2)/p) times the p-energy norm beyond R (the reciprocal radial weight is integrable at infinity). The energy is finite for a smoothly joined angular profile constant on the two far E sectors. It is positive: small Hessian energy and small E-gradient norm force an approximately constant profile in any fixed disk by affine Poincaré with a sector anchor, while the radial estimate bounds deviations from the two limiting means by the small p-energy.

For a prescribed corner jump d, changing the amplitude by |d| and the local length by |d|^((2−p)/(4−p)) scales both terms by |d|^q. Consequently its capacity is G_p |d|^q. In the checkerboard set δ=α^(-1/(4−p)); on each rescaled disk both the Hessian and drag terms then carry the same prefactor δ⁻².

For an upper bound, assign constants to the two E squares (as usual with affine-period increments) and insert local near-minimizers of the corner energies at scale δ. They may be truncated to angular templates outside any sufficiently large rescaled radius R, with an arbitrarily small extra energy before rescaling. To justify this, subtract the angular template, use the radial mean estimate and annular sector Poincaré to bound the L^p deviation from the assigned constant divided by R by the tail p-energy norm, and cut off in [R,2R]. For the Hessian error, the affine part on that annulus is controlled by the L^p norm of the deviation on a fixed sector fraction: the cutoff cost norm is bounded by C(||D² deviation||₂+R^(-1-2/p)||deviation||_(L^p(E sector rings))). Both terms tend to zero in the tail. Extend the resulting angular templates through the remaining unpenalized square and keep constant E values away from the corners; all fixed-region strain costs are lower order. This provides the upper capacity sum.

For a matching lower bound, the trial already gives total energy O(δ⁻²) and E-gradient p-energy O(δ^(2−p)). At any fixed outer circle, the sector means approach their respective square means (Poincaré and trace on the E squares). At each vertex rescale by δ and subtract a common local additive constant. The rescaled Hessian energy is bounded and local affine parts of the gradient are bounded by its L^p control on E sector fractions. Weak H² compactness on disks then yields local limits. Their far sector means have the corresponding lifted outer-square difference: from rescaled radius R out to the original fixed outer circle, radial Hölder bounds the discrepancy by C R^((p−2)/p), uniformly in α. Pass to the limit for each R and then let R→∞. In particular these jump differences are bounded; taking limits relative to one square constant is legitimate. Disjoint vertex disks and lower semicontinuity give at least the sum of the limiting corner capacities. The four lifted jumps are d,d,d−1,d−1 up to signs, and ∑|jump|^q is minimized at d=1/2 with value 2^(2−q). This proves the coefficient.

## Superquadratic pure drag

Let Q_p be the minimum of ∫_E |∇u|^p over independently W^{1,p} functions on the two closed penalized squares, in their periodic lifts, whose vertex values agree whenever the two E squares touch, with the prescribed affine increments. Morrey continuity for p>2 makes vertex values meaningful. Q_p is strictly positive: a zero cost would make the lifted E squares constant, which is inconsistent with all four jumps vanishing; coercivity modulo the common additive constant follows from square Poincaré/Morrey and the shared vertex constraints. At finite α, H² stream functions are continuous, so restriction to E yields a lower bound F_(α,p)≥α Q_p.

For the reverse bound, approximate an admissible pair in W^{1,p} by functions constant near each matched vertex. Replacing u by its vertex value in a disk of radius r costs vanishing W^{1,p} error: the sector's scaled Morrey bound controls the cutoff contribution by the local W^{1,p} gradient norm, which tends to zero. Smooth the remaining edge-interior data on each square without changing the corner constants and extend the smooth data and first derivatives across the complementary squares. This can be done with edge collars joined to common constant disks at the corners and a fixed smooth interior interpolation. The resulting affine-periodic H² trial has fixed finite strain energy for each approximation. Divide by α, send α→∞, then take the approximation error to zero. This proves the positive leading p-capacity.

For flux amplitude t the exact scaling is F_(α,p)(t)=t² F_(α|t|^(p−2),p)(1) for t≠0. In particular the subquadratic limiting flux power is q, not the local drag power p. The result does not treat a joint p→2 limit or simultaneous linear and nonlinear penalties.

Run `python3 check.py | cmp - replay.txt`. It verifies the balance and flux exponents by exact arithmetic; it does not evaluate G_p or Q_p numerically.
