# A finite-resistance triple junction with a uniform thin-arm error bound

Author-checked, not independently reviewed or measured. This is a static, insulating-side, scalar model; a prismatic 3D specimen with translation-invariant terminal driving reduces exactly to this plane problem per unit length. It omits exchange with surrounding bulk, anisotropy, charged defects, transients and real process tolerances.

[Sinzig et al., JES 171 (2024), 040505](https://doi.org/10.1149/1945-7111/ad36e4) impose common potential plus current conservation at grain-boundary intersections in their reduced model and check conservation in a three-boundary example. This note does not claim that their data contradict that assumption. It asks a separate mathematical question: when does a shrinking but finitely conducting junction preserve nonzero voltage drops? Graph-like spectral limits, e.g. [Exner and Post (2005)](https://doi.org/10.1016/j.geomphys.2004.08.003), address a different spectral/volume scaling. The exact regular-polygon response used below is *known*, [Blair-Stahn and Wilson](https://arxiv.org/abs/math/0703826). Our calculation combines that established core with conducting thin arms and a uniform error estimate.

## Geometry and statement

Let D be a fixed regular hexagon of side length one, with alternate sides E_i carrying three disjoint straight rectangular arms. Core and arm widths are scaled by ε, arm lengths L_i>0 fixed; attach each arm to the complete side ε E_i and extend it along the exterior normal. These outward sectors are disjoint. Each arm has conductivity σ_i/ε, σ_i>0 fixed, so its one-dimensional conductance is k_i=σ_i/L_i. Core conductivity is λ>0, arbitrary and possibly ε-dependent. Outer arm ends have constant prescribed potentials U_i; other exterior sides are insulating. Let E_ε,λ(U) be the minimum integral of conductivity times squared gradient. Let P be orthogonal projection onto the subspace perpendicular to constants, and let Λ=√3 P be the unit-conductivity regular hexagon core response, with energy dᵀΛd at constant contact voltages d_i.

Define

    F_λ(U) = min_d [Σ k_i (U_i−d_i)² + λ dᵀΛ d].

There is C depending only on the fixed arms and the hexagon, independent of λ>0, ε sufficiently small, and U, such that

    0 ≤ F_λ(U)−E_ε,λ(U) ≤ C ε min(λ,1)² ||P U||².

In particular the effective response error is O(ε min(λ,1)) relative on the nonconstant subspace, uniformly across the insulating, finite and equipotential core limits. When the k_i equal k, the reduced coefficient on that subspace is k λ√3/(k+λ√3). At k=λ=1 this is √3/(1+√3)≈0.634 of the ideal equipotential coefficient, even as ε vanishes. The three-arm law conserves current but does not force equal arm voltages at finite λ.

## Proof

Use y in (0,1) for transverse arm coordinate and x in (0,L_i) for axial distance from the core. The rescaled arm energy is σ_i∫(|u_x|²+ε^(-2)|u_y|²). Scaling the core in both plane directions leaves the transverse core energy λ∫_D|∇u|² unchanged; interfaces require matching traces. The upper bound E≤F follows by using affine arm potentials constant over y and the harmonic core solution with constant traces d_i, remaining sides reflecting.

For the lower bound let d* be the minimizer defining F, and denote this lifted trial by u*. Write any competitor as u*+w. It has zero perturbation at outer arm ends. On each interface write the trace w_i(0,y) as its cross-section mean plus fluctuation z_i(y). Let f_i be the outward core flux on E_i for the core part of u*, with unit conductivity. Then ∫ f_i=(Λd*)_i. Integration by parts cancels all mean contributions to the energy cross term: the arm outward core-end derivative contributes −k_i(U_i−d_i*) times the mean, and reduced stationarity gives k_i(U_i−d_i*)=λ(Λd*)_i. Remaining cross energy is 2λΣ∫f_i z_i.

The flux operator on this fixed hexagon satisfies ||f||_(L²)≤C||P d*||. In the interior of a flat electrode it follows from harmonic reflection after subtracting the constant voltage. At each corner the adjacent boundaries are a constant Dirichlet edge and a zero Neumann edge with angle 2π/3. Subtract the adjacent constant. Expansion in the angular eigenfunctions of this wedge gives finite-energy powers r^((m+1/2)π/(2π/3)), m≥0; the first power is 3/4, giving a square-integrable side derivative near the corner. To see the coefficient control, use the Fourier coefficients of a trace at a fixed intermediate radius with finite L² norm; on a disk of half that radius the higher terms and differentiated series are geometrically convergent. The operator is linear on a finite-dimensional set of boundary constants and vanishes for constants, yielding the stated uniform norm. These arguments also justify the integration by parts with H¹ competitors: the normal derivative is represented by that L² function on the active sides, zero elsewhere; approximating away from corners gives the same weak flux (there is no point term, as the integral of the gradient over small corner arcs tends to zero).

For a general arm perturbation w, subtract its section mean at every x to get z(x,y). Cross-sectional Poincaré bounds ||z||≤C ε E_arm(w)^(1/2); its x derivative has norm bounded by C E_arm(w)^(1/2). Since z vanishes at the outer end, integrating the x derivative of ||z(x,·)||² gives ||z(0,·)||²≤C ε E_arm(w). Thus if E_a(w) is the total arm energy of the perturbation, the cross term has magnitude ≤C ε^(1/2) λ||Pd*|| E_a(w)^(1/2). The competitor energy contains +E_a(w) and nonnegative core quadratic energy in addition to F and the cross term. Completing the square yields E≥F−C ε λ²||Pd*||².

Subtract the common mean of U throughout. The finite-dimensional stationarity equation (K+λΛ)d*=KU with K=diag(k_i) gives ||d*||≤C||PU|| and λ||P d*||≤C||PU|| from Λ=√3 P. This proves the full bound. The reduced energy satisfies F≥c min(λ,1)||PU||²: from PU=P(U−d)+Pd and the lower bounds on K and Λ, take the minimum. This gives the relative estimate.

For the known regular hexagon matrix one may also check it by harmonic conjugation. With side and following gap indexed counterclockwise, the conjugate's gap voltages v obey I_j=v_j−v_{j−1} on the original electrodes. Its total currents on those gaps are U_j−U_{j+1}. Rotating by one side identifies the two response matrices. Rotation by two sides and symmetry give Λ=gP, and the backward cyclic difference D satisfies D Dᵀ=3P. The two boundary identities give g²=3 and positive energy fixes the sign. This is the hexagonal specialization of the cited known result.

## Scope and replay

The middle regime is driven by scale-invariant planar core energy and arms with fixed longitudinal conductance; if core and arm are both assigned the *same* conductivity σ/ε then λ grows and the ideal junction is recovered. Real grain triple lines need identified normal/axial conductivities and bulk exchange before deciding which regime matters. Geometry, safety, or manufacturing conclusions do not follow. An explicit mixed-conductivity PDE error constant is not supplied.

The checker uses exact integer/rational arithmetic for D Dᵀ=3P, the symmetric reduced coefficient and its 0.6339–0.6340 enclosure, and illustrates the λ crossover. Run python3 check.py and compare replay.txt.
