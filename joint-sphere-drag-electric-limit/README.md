# Joint fine-particle and large-drag limit for blocked permeability

Author-checked wall-penalty model, not independent peer-review or a physical measurement. The [spherical wall limit](https://github.com/SHIN09-git/microstructure-transport-limits/blob/389308fc9a29893eb0059310465b6a621cd8bea8/stokes-sphere-wall-penalty-crossover/README.md) and the [large-drag electrical split](https://github.com/SHIN09-git/microstructure-transport-limits/blob/f2b7c3a36f879db1a8490543621268b5d68fd847/large-drag-topology-electric-split/README.md) give a sequential limit. A joint limit cannot be inferred simply by interchanging those limits. The following proof gives a window with a sharp simultaneous coefficient.

## Window and conclusion

Use a fixed smooth periodic pore Y with original no-slip wall and positive solid volume, and a fixed Lipschitz drag region E⊂Y. Let C=Y\overline E satisfy the finite separated Lipschitz component conditions of the split theorem; define W as its winding span and N=W^⊥. Use one round sphere of radius r=ℓ² in each full mesh cell inside E with mesh-scale boundary clearance, and no spheres elsewhere. The wall law has normal dissipation β_n=α/ℓ, zero tangential penalty, and finite β_n for each specimen (optional zero total flux per sphere). Assume

    α=α_ℓ →∞,      α_ℓ ℓ→0.

Then the response P_ℓ on W tends to the unpenalized Stokes response in C. On N the rescaled response satisfies

    α_ℓ e·P_ℓ e → (3/(4π)) e·K_perfect e,

with the same blocked directional electrical problem as the split theorem. For e∈W and f∈N, √α_ℓ f·P_ℓ e→0. Neither α of order ℓ⁻¹ nor the hard no-penetration condition is covered by this coefficient. This is not a simultaneous statement about geometry-dependent independent calibration parameters.

## Rescaled blocked problem

To analyze α_ℓ e·P_ℓ e, rescale velocity and optimize 2∫ e·v minus the energy

    A_ℓ(v) = (2/α_ℓ)∫|Dv|² + (1/ℓ)∑_spheres ∫|v·n|².

Use the annulus Korn extension U of the wall-penalty theorem, zero-extended across the original no-slip wall. The full H¹ bound is ||U||_(H¹)²≤Cα_ℓ A_ℓ; no divergence preservation inside the spheres is required. The sphere volumes sum to O(ℓ³). The earlier scaled trace estimate yields

    (1/ℓ)∑∫_(sphere)|U−m_Q|² ≤ C α_ℓ ℓ A_ℓ,

where m_Q is the full occupied-cell mean of U. For those means the wall quadratic form is exactly (4π/3)∑_Q ℓ³ |m_Q|². On occupied cells cube Poincaré bounds the squared difference between U and the stepwise means by Cα_ℓℓ² A_ℓ. The rest of E is in a mesh-scale Lipschitz boundary collar, with ||U||² there at most Cℓ||U||_(H¹)² by the scaled local graph trace inequality. Hence ||U|_E||₂≤C√A_ℓ, and for bounded-energy sequences the wall square root differs by o(1) from (4π/3)^(1/2)||U|_E||₂. This last estimate uses α_ℓℓ→0 explicitly.

For e∈N take the split theorem potential φ∈H¹(Y) with ∇φ=e on C and g=(e−∇φ)|_E. The force integral differs from ∫_E g·U by o(1)√A_ℓ. Indeed adding velocity in the holes costs at most Cℓ^(3/2)√(α_ℓ A_ℓ) in the integral. In the identity ∫_Y ∇φ·U=−∫_Y φ div U, the divergence is supported in the inserted balls and has L² norm at most C√(α_ℓ A_ℓ). By Hölder and H¹→L⁶, the L² norm of φ there is at most Cℓ||φ||_(H¹). Thus the divergence term is also o(1)√A_ℓ. These estimates give a uniform bound on A_ℓ for maximizing sequences.

Taking an E-restriction weak limit z, the same divergence argument for every ψ∈H¹(Y) with ∇ψ=0 on C gives ∫_E ∇ψ·z=0. By Helmholtz orthogonality from the split theorem, z belongs to the closure S of old-pore solenoidal restrictions to E. Weak lower semicontinuity of the wall term then bounds the limiting optimal value above by

    sup_(z∈S) [2∫_E g·z − (4π/3)||z||²] = (3/(4π))||Proj_S g||².

The reverse bound is obtained by restricting any fixed smooth solenoidal old-pore test to the perforated pore, using its exact zero net flux through each ball (if required), Riemann summation for the scaled wall form, and the vanishing prefactor of the bulk strain. Density gives the supremum over S. The electrical characterization of the projection identifies the coefficient.

## Surviving and mixed terms

In the unscaled problem the sphere extension energy is uniformly bounded. The unscaled wall energy differs in square root from [(4π/3)α_ℓ∫_E|U|²]^(1/2) by at most C√(α_ℓ ℓ) times the unscaled energy norm: apply the same occupied-cell, trace and collar estimates with the factor α_ℓ. Thus a bounded-energy limit vanishes on E. The bulk lower bound is unchanged since strains on the small inserted balls are weakly negligible. Conversely any solenoidal no-slip field supported in C remains an admissible test with zero penalty. Optimizing gives convergence to the C response. The energy identity further implies the unscaled wall term tends to zero for the maximizers (the strain terms converge to the C optimum). The square-root estimate then gives α_ℓ||U|_E||²→0.

Apply the same blocked-load potential formula to such unscaled maximizers, now multiplying the difference by √α_ℓ. Its error is O(ℓ√α_ℓ) uniformly since ||U||_(H¹) stays bounded. The principal term is bounded by ||g||₂ (α_ℓ||U|_E||²)^(1/2)→0. This yields the mixed matrix limit. No assertion about rates beyond this window is made.

Run `python3 check.py | cmp - replay.txt`. The rational diagnostic checks the joint scale algebra and spherical coefficient normalization. The projection and compactness arguments, rather than these finite checks, prove the continuum coefficient.
