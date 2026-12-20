# Saturated sphere-scale wall penalties: exact blocked permeability and sphere capacity

Author-checked wall-penalty theorem, not an independently reviewed or experimental transport claim. Classical [slip Stokes homogenization](https://doi.org/10.1002/cpa.3160440602) and the [single impermeable slip-sphere drag](https://www.sciencedirect.com/science/article/abs/pii/S0301932207000134) are prior art. Here finite normal and tangential wall penalties, up to hard constraints, give an explicit sphere capacity in the **localized** high-drag region. The blocked leading coefficient is its reciprocal times the [perfect-conductor tensor](https://github.com/SHIN09-git/microstructure-transport-limits/blob/f2b7c3a36f879db1a8490543621268b5d68fd847/large-drag-topology-electric-split/README.md), not an average interfacial area penalty. This treats the window omitted from the [small sphere-strength joint limit](https://github.com/SHIN09-git/microstructure-transport-limits/blob/545a19ec94b72b913c438498a8c98ab901ad57cb/joint-sphere-drag-electric-limit/README.md).

## Model and result

Use the same fixed old no-slip pore Y, a Lipschitz selected ball-bearing region E and complement C as in the joint note. In each sufficiently cleared full grid cell of E put one sphere of radius r=ℓ². On each sphere require **zero net normal flux per particle**, including when finite normal permeability is allowed. This permits annular solenoidal joining; hard no penetration automatically satisfies it. Penalize squared normal and tangential traces by β_n,β_t with β_i r→γ_i∈[0,∞]; an infinite β imposes zero for that component. Assume at least one γ_i>0. Write W for the winding span of C and N=W^⊥. The tensor P_ℓ on W converges to the C Stokes response, and for e∈N,

    e·P_ℓ e / ℓ → e·K_perfect e / c(γ_n,γ_t),

where

    c/(4π) = [3γ_n + 6γ_t + (3/2)γ_nγ_t] / [9 + 3γ_n + (9/2)γ_t + γ_nγ_t].

Use the continuous limiting formula at infinite parameters. In particular c=4π for hard no penetration with freely slipping tangential velocity, and c=6π for no slip. Mixed entries between W and N, divided by √ℓ, tend to zero. This is an exact leading asymptotic for the specified fixed pore and sphere locations, not a finite-strength equality or a geometric recipe for particle wall properties.

## Exterior sphere computation

Work on the unit sphere with viscosity one and e the unit far velocity, choosing the polar axis along e. In exterior radius s let

    u_r = cosθ (1−A/s+B/s³),
    u_θ = −sinθ (1−A/(2s)−B/(2s³)),
    p = −A cosθ/s².

Direct differentiation gives divergence zero and the homogeneous Stokes equations. At the sphere, the radial stress is (3A−6B)cosθ and the tangential stress is −3B sinθ. The outward normal of the *fluid* is −e_r there. The variational boundary equation, stress traction plus the componentwise velocity penalties equal to zero, gives

    3A−6B = γ_n (1−A+B),
    3B = γ_t (1−A/2−B/2).

For an infinite coefficient use its zero-velocity condition instead. This field has zero net normal flux. Solving gives A=c/(4π) above. The dissipation (twice the strain norm plus wall penalties) equals the limiting work on the outer far sphere by integration by parts, namely 4π A. In the work integral the only leading stress term is 3A cosθ/s² in the radial direction; its dot product with e integrates to 4πA. Equivalently the field minimizes the exterior dissipation among velocities that approach e; the variational cross term with any alternative that is exactly e beyond a finite radius vanishes, since the difference at infinity is O(s⁻¹) and its work tends to zero. By scaling a radius-r sphere with far velocity h has capacity cost c r |h|². The field and derivative defects outside distance R are O(r/R) and O(r/R²) times |h|, uniformly for nonnegative strengths, including hard constraints.

## Local-to-global capacity at the saturated scale

For P_ℓ/ℓ, rescale the optimization so its energy is ℓ times the original dissipation, denoted A_ℓ. Sphere Korn extensions satisfy ||U||_(H¹)²≤C A_ℓ/ℓ. The trace/cell inequalities of the base wall theorem with max β_i≥c₀/r give ||U||_(L²(E))²≤C A_ℓ: on full occupied cells this follows from the chosen trace component, and the leftover O(ℓ) Lipschitz collar is controlled by Cℓ||U||_(H¹)². At sphere volumes O(ℓ³) total, div U is supported on the holes, so against any fixed H¹ potential its integral is at most Cℓ ||U||_(H¹) times the potential's H¹ norm. Thus, for a blocked force e, replacing ∫e·v by ∫_E(e−∇φ)·U costs O(√ℓ)√A_ℓ; use a potential with ∇φ=e on C. The same estimate for potentials with gradient zero on C forces every weak L²(E) limit into the restriction subspace S of the split theorem. In particular maximizing sequences have bounded rescaled energy.

For the lower bound on the energy, choose in each occupied cell a dyadic annulus among radii between ℓ^p and ℓ^q for fixed 1<q<p<2. Choose one with at most the average shell gradient energy; there are order |log ℓ| disjoint candidates. Let m_j be its mean velocity. Across that annulus interpolate from the original velocity to the constant m_j. Subtract an annulus Bogovskiĭ correction to the divergence of the interpolation with zero trace, bounded in gradient norm by the annulus gradient energy using Poincaré. Its divergence data have integral zero, since the sphere flux is zero and a constant has zero total flux through the inner sphere of the annulus. Extend by the constant beyond the annulus. The sphere capacity gives a lower bound for the inner bulk plus wall energy up to a cost C times the selected annulus gradient energy. Summed and multiplied by ℓ, that cost is O(A_ℓ/|log ℓ|).

The annular mean differs from the full-cell mean by at most Cρ_j^(-1/2)||∇U||_(L²(cell)), by the cube mean-zero L⁶ bound on that annulus of radius ρ_j. With weight ℓ r per sphere, the squared total error is O(r/ℓ^p)A_ℓ=o(1) A_ℓ. The cell means themselves approximate U in L² on these cells up to O(ℓ A_ℓ) squared error. The unoccupied boundary collar may carry bounded L² norm but has vanishing measure, so contributes weakly zero. Since ℓ r=ℓ³, we obtain the sharp lower limit c||z||² for the local drag energy of a weak limit z∈S.

For the upper energy construction, start with any smooth old-pore solenoidal velocity v. Near each sphere center freeze the ambient velocity to its value there, using a transition ring of radius R=ℓ^q and the same solenoidal annulus correction. This costs O(R³ ||∇v||_∞²) per site since the change is O(R ||∇v||_∞). Insert the exact sphere profile with that far constant, cutting the decaying correction off on an inner ring of comparable radius. Its additional cost relative to the exterior capacity is O((r²/R)|v(center)|²) per site by the exterior decay and another annular correction (all net fluxes vanish). Multiplying by ℓ and summing over O(ℓ⁻³) sites, the two error terms tend to zero because ℓ⁻²R³→0 and ℓ⁻²r²/R=r/R→0; cross-energy estimates follow by Cauchy–Schwarz. The capacity sum is a Riemann sum on E. The local changes vanish in L² for these fixed smooth tests (the squared defect per cell is O(r² R+R⁵)); the force converges. Optimizing via density gives sup_(z∈S)(2∫_E g·z−c||z||²)=||Proj_S g||²/c, proving the blocked coefficient.

## Surviving and mixed directions

For the unscaled energy, the full-cell estimate gives ||U||² on occupied cells at most Cℓ times local gradient plus wall energy. The smooth-wall collar contributes O(ℓ) times the global H¹ norm. Bounded unscaled energy therefore forces the limit to vanish on E. Conversely every test supported in C is admissible with zero particle penalty. Lower semicontinuity after zeroing hole strains gives convergence to the C optimization. For the maximizing fields the energy identity forces exterior strain convergence strongly and the total particle penalty to vanish; strain energy in annuli inside E then vanishes too. The sphere extension and torus Korn inequality give strong H¹ convergence of U to the C optimizer. Consequently ||U|_E||²/ℓ→0: use the local occupied-cell estimate and the vanishing local strain/penalty there, and use the collar estimate on U minus its strong H¹ limit (which vanishes on E). A blocked force evaluated on these unscaled maximizers equals ∫_E g·U up to O(ℓ) by the potential argument; division by √ℓ now tends to zero.

Run `python3 check.py | cmp - replay.txt`. It checks the sphere stress equations, capacity expression and classical limiting factors by rational arithmetic. The diagnostic does not solve a material pore or replace the joining/limit proof above.
