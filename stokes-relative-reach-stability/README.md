# Sharp relative Stokes permeability stability under a common reach bound

Author-checked continuum result, not an experimental or manufacturing guarantee. Tiny connected obstacles can destroy unconditioned stability, even with extensive matched readouts; see [the hidden-drag example](https://github.com/SHIN09-git/microstructure-transport-limits/blob/ac9dda82141541f9b504f17e1f42633f076ffdb6/stokes-hidden-drag-matched-observables/README.md) and classical [Allaire perforated-domain theory](https://researchportal.ip-paris.fr/en/publications/homogenization-of-the-navier-stokes-equations-in-open-sets-perfor-2/). Shape differentiation for Stokes is established methodology, e.g. [Kovtunenko–Kunisch](https://static.uni-graz.at/fileadmin/_Persoenliche_Webseite/kovtunenko_victor/sicon18.pdf). The result proved here is a uniform *relative* volume-discrepancy law with the optimal reach power in dimension three. It is not a scalar-conductivity argument; compare the separate [weighted conduction result](https://github.com/SHIN09-git/microstructure-transport-limits/blob/f71346bf53ebd9a7e0b7dcb26c454c643fa8264b/edge-transport/linear-volume-stability.md).

## Theorem

Let X,Y be two periodic fluid regions in the unit three-torus with nonempty smooth solid and fluid, embedded two-sided C² interfaces and common reach lower bound 0<ρ≤1/8. Use unit-viscosity stationary periodic Stokes flow with no slip on the solid. Let Δ=|X△Y| after whatever translation is applied. If Δ≤cρ³ with a dimension-only sufficiently small c, their permeability tensors satisfy

    exp(-C Δ/ρ³) P_X <= P_Y <= exp(C Δ/ρ³) P_X

in Loewner order, with no lower bound needed on a particular directional permeability. The linear dependence on Δ and the exponent 3 on inverse reach cannot each be improved uniformly in this formulation. There is no conclusion from phase statistics in place of registered phase-volume discrepancy, nor from a few uncalibrated measurements.

## 1. Interpolate the signed surfaces and charge only the actual changed volume

Let d_X,d_Y be signed distances, negative inside fluid. Both lack a global smoothness continuation away from the boundaries, which is unnecessary. Put R=C_0 Δ^(1/3). Two-sided rolling balls of radius ρ imply that if a boundary point is farther than R from the other boundary, a radius-cR ball of opposite label lies in the mismatch. Likewise sufficiently far from both boundaries opposite labels would contain a whole radius-cR mismatch ball. Along with the unsigned-distance implication of Hausdorff closeness this gives ||d_X−d_Y||∞≤C R (choose R small relative to ρ). In a fixed collar of width cρ, the two signed-distance Hessians are bounded by C/ρ by the normal tube formula. Central difference estimates at step sqrt(Rρ) show their gradients differ by O(sqrt(R/ρ)). This is only a smallness argument, not the final error exponent.

Use the negative set of f_t=(1−t)d_X+t d_Y for t∈[0,1], and its zero set for Γ_t. The moving surfaces stay in the common smooth collar with |∇f_t|≥c and ||D² f_t||≤C/ρ. Locally at scales cρ they are single graphs: use short reference-normal segments for which f_t is strictly monotone, crosses exactly once, and directions are close. For two nearby points x,y on Γ_t a Taylor bound gives |n_t(x)·(y−x)|≤C|y−x|²/ρ; for more distant pairs the same inequality follows by increasing C. This tangent-ball quadratic inequality yields two-sided reach ≥c'ρ: a point x+s n_t(x) with |s|≤c'ρ is strictly closer to x than to any other y on Γ_t. Opposite labels outside the tube were excluded, so no disjoint sheets are inserted. For smooth signed distances use this moving-boundary path directly; otherwise convolve each signed distance by a small periodic positive smooth kernel, use the same uniform estimates and let that smoothing scale vanish. Near the interface the original C² signed distances are approximated in C².

For its outward normal velocity V_t=-∂_t f_t/|∇f_t|, the exact swept-volume cost is

    ∫_0^1 ∫_(Γ_t) |V_t| dS dt = Δ.

Indeed at a fixed spatial point f_t is linear in t and crosses zero once if and only if its two endpoint signs differ (ignore the endpoint null sets). Integrating across the moving surfaces by the normal-coordinate area formula or coarea gives the asserted identity; stationary regions with both signed distances zero have no swept volume. It uses no estimate by the maximum height of the moving graph. In the smoothed argument use Δ of the smoothed endpoint sets, which converges to Δ.

## 2. A relative derivative bound for no-slip dissipation

For a constant load e let u_t,p_t solve -Δu_t+∇p_t=e and div u_t=0 in the periodic fluid with zero boundary velocity. The directional compliance is k_t=e·P_t e=∫e·u_t=∫|∇u_t|². For a smooth moving boundary the Eulerian derivative u'_t solves the homogeneous Stokes equation with boundary value -V_t ∂_n u_t and zero divergence. This follows by differentiating the Dirichlet constraint and the fixed spatial equation on each interior compact set (or the equivalent Piola pullback). Differentiating the compliance has no separate surface term because u_t=0 there. Test the derivative equation with u_t, which has zero boundary trace; then integrate the original equation against u'_t. Since incompressibility and no slip imply n·∂_n u_t=0, the pressure traction does not contribute. Thus

    k'_t = ∫_(Γ_t) |∂_n u_t|² V_t dS .

Use a boundary chart of radius cρ about the point on Γ_t, with uniform normalized C^{1,α} norm supplied by the reach bound. The constant body force is absorbed into the pressure on this local Euclidean lift (subtract e·x). For the homogeneous Stokes system with zero velocity on the chart's true boundary use the scaled local boundary Lipschitz estimate, e.g. [Choi–Dong, (2.27) and Theorem 1.4(b)](https://arxiv.org/abs/1805.02506). Its gradient/pressure average can be bounded by Cρ^(-3/2) times the local L² gradient norm: take the pressure modulo a local constant, and apply the divergence right inverse on a slightly larger uniformly Lipschitz chart cap with zero boundary trace to bound its L² oscillation by C||∇u_t||₂. This is a local estimate, so no global pressure bound depending on the pore topology is assumed. Hence |∂_n u_t|²≤Cρ^-3 k_t pointwise on Γ_t. Integrate |k'_t|≤Cρ^-3 k_t∫|V_t| with the swept-volume cost. The two Gronwall inequalities work also when k_t vanishes in a direction; no division by k_t is needed.

In the smoothing passage the endpoint domains converge by C²-small maps constructed in fixed smooth transverse ambient coordinates. Their Piola pullbacks send divergence-free no-slip velocities to admissible ones and converge in both energy comparison directions (they use first and second derivatives of these near-identity maps). Their mean is preserved exactly under a periodic map T=id+ψ: ∫((DT)/det DT)u∘T^-1=∫DT u=∫u, because ∫Dψ u=0 after zero extension and divergence cancellation. This also handles zero directional compliance at the endpoints. Passing to the limit proves the tensor comparison.

## 3. Sharpness of each power

At fixed reach, use a flat periodic fluid slit of width a between no-slip walls. Its in-plane permeability is a³/12; varying one wall by Δ gives a nonzero first-order relative change. Thus o(Δ) cannot hold at fixed reach.

For the reach power, consider an axisymmetric fluid duct winding along the first coordinate, with cross-section radius R_d(x) over x∈[-1/2,1/2] periodic. Fix K large, keep ρ small, and smoothly vary d∈[ρ,Kρ] with

    R_d(x)^2=b(x)+ρ²+(d²−ρ²)χ(x/(Kρ)).

Here b=x² near zero, is positive away from zero and smooth periodic with small fixed maximum, and χ=1 on [-1,1], nonnegative, supported in [-2,2]. For small ρ, the maximal radius is less than 1/8. The profiles are nested, have |R'|+|R R''| bounded independently of K,ρ, and radius at least cρ. For reach, for boundary points (x,R(x)ω), (x',R(x')ω'), the normal dot-product remainder is controlled by the one-dimensional Taylor remainder C|x−x'|²/ρ plus R(x')(1−ω·ω'). The latter is bounded by the transverse position discrepancy squared divided by 2R(x). This gives the same two-sided tangent-ball criterion and reach cρ uniformly. The total swept volume is O_K(ρ³).

In the small throat |x|≤ρ has radius comparable to ρ. The flux q through every disk is constant. No-slip cross-section Poincaré and Cauchy–Schwarz give q²≤C R^4∫_disk |∇u|². Integrating that throat region shows permeability at most Cρ³. At d=Kρ use a unit-flux compact interior-profile straight-pipe current and its divergence-preserving Piola transform under the disk-radius map (x,y)↦(x,R_d(x)y). The transformed velocity is O(R^-2) and its gradient is O(R^-3) using the above derivative bounds. Its dissipation is at most C∫R_d^-4 dx≤C(Kρ)^-3, proving permeability at least c(Kρ)³. Choose K large fixed, making the ratio exceed two. If a uniform bound with ρ^-p, p<3, were possible, subdivide the nested path so every step has Δ≤cρ³. Its summed Δ is O_K(ρ³). The resulting bound on the complete ratio would tend to one, a contradiction. This uses only one nonzero axial permeability component, allowed by the theorem.

Replay verifies analytic scaling and the slit prototype, not a numerical flow solver: python3 check.py | cmp - replay.txt.
