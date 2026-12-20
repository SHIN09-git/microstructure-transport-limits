# No finite set of smooth flexoelectric loadings identifies a bulk coefficient from complete boundary traces

Research draft, author self-checked; no independent review or experimental data. This is a linear continuum inverse result in a prescribed constitutive gauge, not a statement about the microscopic separation of surface and bulk response. See [Dreyer, Stengel and Vanderbilt](https://doi.org/10.1103/PhysRevB.98.075153) and [Stengel](https://doi.org/10.1038/ncomms3693) for that distinction. It complements the [two-weight boundary recovery](../flexoelectric-boundary-two-weights/README.md): two detector weights and an actuator continuum suffice in that constant-permittivity case, but arbitrarily many detector weights cannot substitute for finitely many fixed prescribed loadings on an unrestricted coefficient class.

**Theorem.** Let Ω be a smooth bounded sample with known smooth symmetric uniformly elliptic dielectric tensor ε(x), grounded potential, and unknown scalar coefficient contrast supported inside a prescribed nonempty interior open ball. For every finite family of known smooth prescribed displacements u_j, measurement of the **entire boundary conormal flux** for each corresponding polarization P_j=g T(u_j), T=Δ−∇div, has an infinite-dimensional nullspace of smooth compactly supported coefficient contrasts. It persists around positive baselines by scaling. It also holds for finite deterministic adaptive experiments of this type and, additionally, any fixed finite linear constraints on g. The proof works even if T(u_j) is replaced by any fixed smooth vector multiplier. This does not cover a finite-dimensional constitutive prior, nonlinear loading-dependent polarization, infinitely many time-dependent excitations, unknown actuations that change with g, or actual instrument noise. No finite computation searches for the unknown perturbation; the existence argument is constructive at the level of a local smooth linear system.

## From electrical data to an annihilator

Write D=−div(ε∇). If h solves Dh=0 in Ω and φ_j solves D φ_j=div(g V_j) with zero Dirichlet boundary, where V_j=T(u_j), Green's identity gives
     
     ∫_∂Ω h (ε∇φ_j)·n = ∫_Ω g B_j h,     B_j=V_j·∇.

This applies to contrast data since the polarization perturbation is supported away from the boundary. Every smooth boundary test extends harmonically for D. Thus a compact contrast g annihilating all receiver functions B_j h produces zero entire conormal flux.

We show there is a nonzero real smooth scalar differential operator L on a small ball with
     
     L B_j = Q_j D   for j=1,…,J,
     
for some local smooth Q_j. Choose an integer m big enough, with L allowed order m, Q_j order m−1. In dimension d, let N_m=binom(m+d,d) be the number of coefficients of a scalar differential operator of order ≤m. Equating coefficients of each composed operator gives J N_(m+1) linear equations in N_m+J N_(m−1) scalar coefficients. It is a smooth **pointwise** matrix problem: the unknown coefficients are on the left in each composition, so differentiation acts only on known operator coefficients. For large m the count difference
     
     N_m − J [N_(m+1)−N_(m−1)] > 0,
     
since the first term grows like m^d and the bracket only like m^(d−1). Pointwise this gives a nonzero kernel. No nonzero kernel vector has L=0: if Q_j D vanishes in coefficients at a point, take the greatest order with a nonzero Q_j coefficient there. Its principal symbol times the elliptic principal symbol of D would have to vanish as a polynomial, impossible without zero nonzero-order coefficient. This argument descends through all possible orders and is unaffected by derivatives of D, which are lower order.

On a smaller ball where the coefficient matrix has constant maximal rank, solve for pivot components using a fixed nonsingular minor, taking one free component equal to 1 and the others zero; rank maximality makes all remaining equations follow. This yields a smooth real kernel section, and L is nonzero at every point of that ball. For f∈C_c^∞ there, set δg=L^t f using the formal transpose. It annihilates every B_j h by integration by parts, since L B_j h=Q_j D h=0 there. The image is infinite-dimensional: pick infinitely many pairwise disjoint small subballs and on each choose f with L^t f nonzero. Such an f exists since L is nonzero on every subball, so the local adjoint cannot vanish on all smooth tests. Their output supports are disjoint, hence independent. Finitely many linear constraints leave an infinite-dimensional subspace. In the adaptive deterministic case follow the finite baseline transcript, use its selected smooth actuator family in the construction, and the resulting spectrum gives the same whole trace after each step by induction.

## Simpler explicit subcase

For constant permittivity, if each component of every V_j is a finite real combination of polynomials times exp(i k·x), take a fixed finite symmetric set of all frequencies k. For each k let m_k be the largest coefficient polynomial degree there. Because ∂_i h is harmonic, applying Δ^(m_k+1) to p∂_i h gives zero for deg p≤m_k. Consequently the real constant-coefficient product over k of (Δ−2 i k·∇−|k|²)^(m_k+1) annihilates all B_j h. This gives explicit contrasts by applying its transpose to an arbitrary smooth localized bump. Only this subcase uses constant-coefficient symbols; the dimension-count argument above treats arbitrary smooth loadings and variable dielectric.

Run python3 check.py | cmp - replay.txt for order-count witnesses and a simple exact polynomial-symbol injection check. The proof of a smooth local highest-rank solution and the infinite-dimensional nullspace is analytical, not empirical.