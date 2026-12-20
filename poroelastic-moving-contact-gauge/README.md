# Exact Biot aliases with moving, frictionless unilateral contact

Author self-check, theoretical small-strain quasistatic Biot half-space with elastic frame, no inertia, zero initial fields, and fixed reference half-space for the mechanical and fluid equations. The indenter could engage a changing subset of that surface. This is not a result about finite deformation of a fluid domain, shear/adhesion/inertia, stress-dependent permeability, or real sensors. [Liu and Wen](https://doi.org/10.1016/j.jmps.2023.105532) explicitly distinguish ideal imposed surface profiles from contact with actual shaped indenter in their forward calculations. [Selvadurai and Samea](https://doi.org/10.1016/j.ijengsci.2020.103246) treat an adhesive/shear-constrained problem, which differs from the frictionless model used here. This note does not dispute their forward results.

The [fixed-partition normal aliases](../poroelastic-mixed-drainage-exact-alias/README.md) do not by themselves allow a moving drainage mask, because Laplace transformation cannot freeze a time-varying contact set. We instead make the elimination **before imposing hydraulic or contact boundaries**, deriving a causal relation for the unrestricted quartet of normal displacement, normal stress, pressure, and flux. This gives equality of observable **solution sets** for the class of moving contact boundary laws below, not a new guarantee of uniqueness or contact regularity.

## Time-dependent relation before closing the boundary

Let notation be as in the preceding notes, h=M div u−α p and Ψ=−M S p/α. The interior equations and shear-free upper surface give, pointwise in time on the reference half-space,

    h harmonic in depth, h(0,t)=−2G Λ w(t),
    (Δ−τ∂_t)Ψ=−τ ∂_t h,      τ=S/κ.

In particular h is instantaneous in w. Set W to the harmonic extension of Λw, and define ψ=Ψ/(−2G). Then h/(−2G)=W and the normalized pressure satisfies
     
    (Δ−τ∂_t)ψ=−τ∂_t W.
     
The corrected field q=ψ−W solves the homogeneous diffusion equation with zero prehistory and whatever boundary trace the chosen pressure history provides. For every causal boundary trace, its transformed decaying mode has normal derivative −√(k²+sτ)q̂ at the surface. The (pre-boundary) causal map for signed normal stress is exactly

    σ_zz=−Z_u Λw−2(Z_u−Z_d) Λ/(√(Λ²+τ∂_t)+Λ) q|_(z=0),

with the square-root notation denoting the causal Laplace multiplier (positive branch for positive real s). The derivation uses the transformed interior constant coefficients but does **not** apply a Laplace transform to a moving boundary rule or commute a time-dependent characteristic mask with this convolution.

Any choice at each (x,t) between p=0 and zero outward flux is a choice between ψ=0 and ∂_zψ=0 because both are multiplied by a nonzero *constant* depending on the material. Thus for two materials with identical Z_d,Z_u,τ, the reduced causal equations and the homogeneous pressure/flux conditions are identical even when the mask varies in space and time. For the earlier rational pair, τ=1, Z_d=2, Z_u=5/2, giving an explicit fixed-α example. Their physical p fields generally differ by an overall fixed, nonzero factor, not equality.

In the stronger [joint hydraulic gauge](../poroelastic-joint-hydraulic-mechanical-gauge/README.md), use physical p instead of ψ: (Δ−τ∂_t)p=−(2J/κ) ∂_t W; set p_h=(2J/S)W and use the stress formula with the corrected p−p_h and coefficient J. In this case materials with common Z_u,J,S,κ have the same pressure and flux too, even under time-dependent calibrated hydraulic boundary laws involving only those observables. The preceding fixed-α normal gauge generally does *not* survive known finite Robin conductance or nonzero calibrated fluid inputs.

## Contact closure

A rigid frictionless unilateral indenter can be described by an identical imposed profile history and the standard gap, positive compressive traction and complementarity relations. All those relations use only w and σ_zz (and indenter position), with zero tangential traction already built into the reduction. Sealing precisely where the indenter is in contact and choosing homogeneous drainage elsewhere uses only that same gap/traction/contact indicator. One may use prescribed indenter depth or an additional scalar normal-load relation; neither introduces material coefficients. The whole reduced problem, including this nonlinear moving boundary rule, is therefore the same between the aliases. For every admissible solution history of A, reuse (w,ψ) in B, or (w,p) for the stronger gauge, and reconstruct its solid field. This yields the same admissible normal force, contact history and normal displacement; when the forward problem has a unique such solution it has the same prediction. If a model prescribes a different rule at zero gap with zero traction, it must use that rule identically for both materials; equality does not depend on selecting one edge convention.

For the equivalence argument the eliminated solid variables are recoverable in the causal finite-energy transform class: for each nonzero horizontal mode at positive s, d=(h+αp)/M, then solve w″−k²w=d′−h′/G with given w(0) and decay; recover v=(w′−d)/k and set the uncoupled transverse component to zero. The trace stress formula and h(0)=−2Gkw(0) enforce zero shear, the horizontal equilibrium follows from the divergence constraint and the vertical equation. All coefficients are algebraic in k and √(k²+sτ) with decaying exponentials; they represent the causal half-space solution with zero prehistory (the 1/s in the explicit particular solution is a causal integral). This argument is in the same localized energy/causal class as the interior formulation; it is not an existence theorem for an arbitrary nonsmooth moving contact rule.

Run `python3 check.py | cmp - replay.txt` for structural invariants and exact mode checks. No moving contact simulation or experiment has been performed; the result is equality of the reduced equations and boundary-constraint sets, not a numerical contact trajectory.
