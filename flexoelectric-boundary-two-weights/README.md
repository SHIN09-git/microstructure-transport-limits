# Two weighted boundary fluxes recover a graded transverse flexoelectric coefficient

Research draft, author self-checked; no independent review, experiment, or readout hardware. We use the fixed-constitutive-gauge scalar model P[u]=g T(u), T=Δ−∇div, introduced in the [periodic probe note](../flexoelectric-graded-contact-probes/README.md). The transverse part is the charge-silent sector for constant g; see the distinct microscopic conventions and surface effects in [Dreyer, Stengel and Vanderbilt](https://doi.org/10.1103/PhysRevB.98.075153) and [Stengel](https://doi.org/10.1038/ncomms3693). This is a bounded-domain **boundary** readout result (no interior potential), assuming known constant permittivity, grounded electric potential, and arbitrary smooth *interior supported prescribed displacements*. Only two boundary weight functions are used, but one must measure both resulting functionals over the continuum of actuations. This is not two scalar readings. Unknown boundary sources or independently changing the constitutive convention are not included.

**Result.** On a bounded connected domain Ω⊂R³ with smooth boundary, two predetermined boundary weight functions suffice to determine g up to a global additive constant; one predetermined weight never suffices. The explicit weights are traces of h₁=x₁ and
     
     h₂=L x₂+Q(x),    Q=(x₁²+x₂²−2x₃²)/2+2x₁x₂,

with any fixed L, including L=0. If the unknown contrast relative to a fixed baseline is supported on a specified compact interior region, sufficiently large fixed L moreover gives an L² stability estimate against the norm of the two measured functionals on the H₀² actuator space. That norm assumes an actuator continuum, not a finite testing protocol.

## Boundary reduction and two-weight uniqueness

For signed fixed units write −Δφ=div(g T u), φ|∂Ω=0. Since u has compact support inside Ω, taking harmonic h and using Green's identity gives, with fixed sign,
     
     ∫_(∂Ω) h ∂_n φ = ∫_Ω g T(u)·∇h .

The right side is the distribution T(g∇h) paired with u, because the constant differential operator T is formally self-adjoint. Thus all actuations with a single weight determine only R_h=T(g∇h). A constant g gives R_h=0 for harmonic h (T kills any gradient). More generally every perturbation of the form χ(h) is invisible to that weight because χ(h)∇h is a gradient; if h is nonconstant this includes χ(h)=h, and constant h is entirely uninformative.

For two weights suppose the difference has both distributions zero. For any harmonic h,
     
     R_h=(Δg)∇h−Hess(g)∇h+Hess(h)∇g.

From h₁ obtain g₁₂=g₁₃=0 and g₂₂+g₃₃=0 in distributions. These identities cancel the first two terms' *first component* for every h. The first component for h₂ hence yields g₁+2g₂=0. Differentiate in the three coordinates and use the h₁ identities to conclude g₁₁=g₂₂=g₂₃=0, hence g₃₃=0, and all Hessian entries vanish. Then the second weight reduces to Hess(Q)∇g=0, and Hess(Q) is invertible (eigenvalues 3,−1,−2), so g is constant on the connected domain. This proof does not require separating variables globally near nonconvex portions of the domain.

## Interior-supported stability with two weights

Fix a compact allowed support K interior to Ω and extend g by zero. Let cutoffs equal one on an open neighborhood of K with support in Ω. The norm of R_h in H^-2(R³) is bounded by a fixed constant times the observed functional norm: evaluate it on global H² tests multiplied by a cutoff, since the distribution is supported in K. Conversely it is the natural extended distribution T(g∇h). The ungraded linear pair e₁,e₂ has Fourier symbols |ξ|² times the projections of those vectors onto ξ-perp. Their squared norms sum to at least 1 (for ξ≠0). Therefore
     
     ||g||_L² ≤ C (||T(g e₁)||_H^-2 + ||T(g e₂)||_H^-2 + ||g||_H^-1)

on R³, by separating low and high spatial frequencies. Meanwhile
     
     L^(-1) R_(h₂) = T(g e₂)+L^(-1) T(g∇Q).

The H^-2 norm of T(g∇Q) is bounded by a fixed multiple of ||g||_L², since ∇Q is bounded on K and T is constant of order two. For L large enough this term is absorbed on the left. The remaining ||g||_H^-1 is removed by compactness of bounded L² functions with support in K as a subset of H^-1. Otherwise a unit-norm sequence with data tending to zero would have a weak L²/strong H^-1 limit with zero data, which by the two-weight proof is constant in Ω and vanishes off K, hence zero; the absorbed estimate contradicts the unit norm. This gives the asserted L² stability for **known interior support**; it does not claim control of an unknown boundary layer or robustness of two coarse electrodes.

Run python3 check.py | cmp - replay.txt for an exact joint-rank check of the differential first-component argument.