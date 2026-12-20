# Exact logarithmic permeability of a Brinkman checkerboard at touching corners

Author-checked two-dimensional continuum theorem, not an independently reviewed result or an experiment. [High-contrast Brinkman homogenization](https://doi.org/10.1137/130908294) and [scalar checkerboard corner singularities](https://doi.org/10.1016/j.jcp.2010.10.033) are related backgrounds; this is a fixed checkerboard geometry and a Stokes–Brinkman variational limit, not a scalar-conductivity asymptotic. It isolates a case outside the separated-component hypothesis of the [large-drag electrical split](https://github.com/SHIN09-git/microstructure-transport-limits/blob/f2b7c3a36f879db1a8490543621268b5d68fd847/large-drag-topology-electric-split/README.md).

On the unit two-torus, divide each coordinate in half and penalize the two odd-parity checkerboard squares E. The other two squares have zero drag. Viscosity is one and the in-plane force is constant. The scalar (by symmetry) mobility satisfies

    k_α ∼ (2/π) (log α)/α,         α→∞.

The same statement holds for in-plane forcing in the three-dimensional extrusion with periodic third coordinate: average velocities over that coordinate by convexity and discard the unused third component. There is no unpenalized winding path in the interiors of the zero-drag squares, but the rate is strictly larger than 1/α. There is no original rigid solid in this example, and no claim about rounding the corners at a fixed positive scale.

## Fixed-flux energy and corner data

The divergence-free periodic velocity can be written v=(∂_y u,−∂_x u); for prescribed mean e_x the function u has increments 0 under x→x+1 and 1 under y→y+1. A periodic rotation combined with half-period translation makes the tensor scalar, so 1/k_α is the minimum energy at this mean. Integration by parts on the torus gives

    energy = ∫ |D²u|² + α∫_E |∇u|².

The energy is coercive on velocities because E has positive area. In the infinite lifted square grid, label the E squares (0,1) and (1,0) by their constants c_A,c_B at the two fundamental positions, with integer addition per y period and no addition per x period. At each of the four vertices per torus, two E sectors of angle π/2 meet. The four differences of their prescribed values, up to signs, are d,d,d−1,d−1, where d=c_A−c_B. Their sum of squares is 1+4(d−1/2)², minimized at 1.

## Upper bound for the fixed-flux energy

Take d=1/2. At each vertex select disjoint fixed outer discs of radius R<L/4, with L=1/2 the square side. Put u equal to a common corner value m (the mean of that vertex's two E constants) on radius δ=α^(-1/2) log α and below. In each E sector interpolate radially to the selected constant by

    u=m+(c−m) f_δ(r),     f_δ'(r)=χ_δ(r)/(r Z_δ).

Use a smooth radial cutoff χ_δ supported on [δ,R], equal to one on [2δ,R/2], with derivative bounded by C/r; choose the integral normalizer Z_δ so f goes from 0 to 1. The radial energy in one E sector is

    (π/2)(c−m)² [1/log(R/δ)+O(log(R/δ)^(-2))].

In each complementary corner sector use smooth angular interpolation between its two neighboring constants inside the same radial formula, flat in angle near the two side rays. This matches both normal and tangential first derivatives across rays. Outside the fixed discs, keep the E constants and smoothly extend the adjacent C values with the fixed collar traces, by a partition of unity on each remaining corner-truncated square; the extension is independent of δ. Such local prescriptions respect the affine periods. The angular construction gives |D²u|≤C/r² in the annuli and zero inside the corner cores; the rest has uniformly bounded Hessian energy. Thus its squared Hessian integral is O(δ⁻²)=o(α/log α). The sum of squared E increments to their respective corner means is (1/2)∑_corners (Δc)²=1/2, and log(R/δ)∼(1/2)log α. It follows that the fixed-flux minimum has limsup at most π/2 after multiplication by log α/α.

## Matching lower bound

For near minimizers the upper bound implies ∫_E |∇u|²≤C/log α and ∫|D²u|²≤Cα/log α. At fixed outer radius R around each corner, let m_±(R) be angular averages on the two E sectors. They differ from the corresponding E-square means by O(1/√log α): apply Poincaré on that fixed square and a trace bound on the fixed interior arc. Add the affine-period shifts to the means in the lifted squares.

For this lower bound take inner radius δ₀=α^(-1/2). On each disc B_(2δ₀), the mean-gradient inequality with a fixed fraction covered by E gives

    ∫_disc |∇u|² ≤ C [∫_(disc∩E)|∇u|²+δ₀²∫_disc |D²u|²] ≤ C/log α.

This follows from Poincaré applied to the gradient and bounding its constant part on the positive-fraction E subset. Another scaled Poincaré/trace estimate applied to u minus its disc mean then makes the two sector means at radius δ₀ differ by only O(1/√log α). No imposed common Dirichlet value at a mathematical point is used.

By Cauchy–Schwarz on each radius with weights r and 1/r, the energy of an E sector between δ₀ and R is at least (π/2)[m_±(R)−m_±(δ₀)]²/log(R/δ₀). The sum for its two sectors is therefore at least

    [π/(4 log(R/δ₀))] [Δc+O(1/√log α)]².

The four discs are disjoint. Regardless of the actual E-square means, their four-jump vector has Euclidean norm at least 1; the four trace errors have norm o(1). The normalized lower energy limit is at least π/2, since log(R/δ₀)∼(1/2)log α. This matches the upper bound and taking the reciprocal proves the coefficient 2/π.

Run `python3 check.py | cmp - replay.txt`. The replay checks the four lifted corner-period charges and their exact minimum, not a numerical velocity field. The continuum logarithmic estimate is the radial and Hessian argument above.
