# Exact large-drag permeability split: topology on surviving paths, conductivity on blocked directions

Author-checked continuum theorem, not independently reviewed and not material data. Classical [Avellaneda–Torquato cross-property relations](https://doi.org/10.1063/1.858194) use viscous spectral relaxation data. Here a different asymptotic cross-property relation identifies the leading coefficient of a strongly penalized Stokes–Brinkman response using a **perfect-conductor electrical cell problem**. It applies to the effective drag field in the [localized wall-penalty example](https://github.com/SHIN09-git/microstructure-transport-limits/blob/402999a9ef7f133c0457737b66944fb692ed4948/critical-wall-drag-location/README.md), after taking its fine-sphere limit at each finite drag.

## Statement

Let Y be a connected fluid pore with Lipschitz boundary in the unit three-torus, the original solid having positive volume. Use no slip on its wall. Write Y=E∪C up to interfaces, with open penalized region E and unpenalized C. Assume C has finitely many Lipschitz components with pairwise separated closures; touching the old wall is allowed. Such hypotheses suffice for the extension and trace statements below. On solenoidal H¹₀(Y) fields v, let P_α be the effective response defined by the quadratic form

    e·P_α e = sup_v [2∫_Y e·v − 2∫_Y |Dv|² − α∫_E |v|²].

Let W be the real span of period vectors of loops in C; N=W^⊥. Let P_C be the original no-slip permeability of C (zero extension into E) and, for e∈N, define

    e·K_perfect e = inf_{φ ∈ H¹(Y), ∇φ=e on C} ∫_E |e−∇φ|².

This is the limit electrical tensor **restricted to N**, in the fluid pore with an insulating original solid, unit conductivity on E and conductivity tending to infinity on C. Then as α→∞:

1. P_α converges to P_C, whose kernel is exactly N.
2. α e·P_α e → e·K_perfect e for every e∈N.
3. For e∈W and f∈N, √α f·P_α e → 0. Thus the rescaled matrix on the split W⊕N tends block-diagonally to P_C on W and K_perfect on N.

If the original fluid Y winds in all three directions, K_perfect is positive definite on N, so the blocked directional rates are genuinely 1/α. No finite-α equality is implied by the result. The perfect-conductor tensor on the whole space need not be finite.

## Topology and an admissible potential

For e orthogonal to all period vectors of C, integrating the constant one-form e·dx along paths in any component defines a single-valued φ whose gradient is e, since each loop period evaluates to zero. Local affine lifts, a finite Lipschitz cover, and normalization of constants give φ∈H¹ on each component. Extend the finitely many local potentials to Y using ordinary Lipschitz extension and cutoffs exploiting separation of the components. The converse is immediate by integrating the affine local representatives along a loop. Thus the constraint defining K_perfect is feasible exactly on N. The electrical limit description follows from minimizing with conductivity L≥1 on C: comparison with a feasible constrained potential bounds the energy, and normalizing constants and taking a weak H¹ limit as L→∞ forces the constraint. Lower semicontinuity on E gives equality to the displayed infimum.

A nonzero loop winding w yields a smooth solenoidal field supported in C with mean w: take the distribution of tangent current along the loop, then convolve with a small periodic smooth kernel supported within its positive clearance. The divergence vanishes since the loop is closed. This gives positive response in any direction seeing a winding. Conversely, for e∈N, such fields supported in C have zero e-directed mean by testing with the potential constructed above and integration by parts. The same is true on solenoidal H¹₀(C), so the kernel is precisely N.

## Variational limit and the rescaled coefficient

The optimizing fluid fields u_α for a fixed load are bounded in H¹ by the old-wall Poincaré and Korn inequalities, and α∫_E |u_α|² is bounded. A weak limit is supported in C and is a valid test field there by the Lipschitz zero-trace identification. Monotonicity and testing on C bound the limit in both directions. Uniqueness and the energy identity then give strong H¹ convergence to the C optimizer, together with α∫_E |u_α|²→0.

For e∈N fix one φ₀ with ∇φ₀=e on C. On every old-pore solenoidal test velocity, the load equals ∫_E g·v with g=(e−∇φ₀)|_E. Rescale the optimizing variable by α. Then

    α e·P_α e = sup_v [2∫_E g·v − ∫_E |v|² − (2/α)∫_Y|Dv|²]
                ↑ ||Proj_S g||²,

where S is the L²(E) closure of restrictions of solenoidal H¹₀(Y) tests. The equality follows by evaluating the monotone limit on each fixed test and then taking the supremum over the closed subspace. By periodic Helmholtz orthogonality on a Lipschitz pore, S^⊥ consists precisely of restrictions of gradients ∇ψ on Y whose zero extension from E vanishes on C (equivalently, with ∇ψ=0 on C). To see this, the zero extension of an S^⊥ vector is orthogonal in L²(Y) to the no-slip solenoidal tests, which are dense in the solenoidal, zero-normal Helmholtz subspace; conversely such a gradient pairs to zero with every test. Therefore projection distance is

    ||Proj_S g||² = inf_{ψ: ∇ψ=0 on C} ∫_E |e−∇φ₀−∇ψ|² = e·K_perfect e.

Positivity if Y has full winding follows from the same test loop in Y, since its nonzero load must be seen by its restriction to E. For the mixed limit use the potential for f∈N: |√α f·P_α e|≤||g_f||₂[α∫_E|u_α(e)|²]^(1/2)→0. All limiting tensor statements then follow by polarization in the fixed finite-dimensional coordinate subspaces.

## An explicit screen coefficient

In a smooth flat pore slit of thickness h, periodic in x and y, let E be the full cross-slit x slab of width w. The complement winds in y but not in x. In the blocked x direction, the electrical perfect-conductor coefficient is h/w: the minimizing electric field is zero outside E and the constant e_x/w inside E, as follows from the periodic voltage balance and Jensen in each line. Hence **α P_α,xx→h/w**, strengthening a mere inverse-drag upper bound. The unblocked y direction instead has nonzero no-slip permeability in the remaining slit segment. This is an exact leading asymptotic, not a laboratory measurement.

Run `python3 check.py | cmp - replay.txt`. The script checks an elementary matrix projection example and exact serial electrical coefficients; the PDE and topology statements use the proof above.
