# The severe-compression coefficient and a contracted-voxel predictor

Analytic note and exact small-graph replay, author self-check. Builds on the [affine separator form](../separator-affine-transport-envelope/README.md) and [robust blocked-column upper bound](../separator-column-blocker-upper/README.md). The continuum coefficient and the finite graph are distinct statements. Neither assumes that a voxel graph has already converged to a physical separator tensor.

## Continuum: solve one constrained horizontal problem

Use t=λ², a(x) the fixed local conductivity, and the weighted-gradient closure (mathcal H) in bulk L² from the [geometric resolvent note](../separator-affine-spectral-prediction/README.md). In (mathcal H) put (g=sqrt a e_z) and define
     
     C = inf{ ‖v_⊥‖² : v∈ H, v_z=−g_z } .
     
If the constraint is feasible, then for the vertical-gradient experiment (F(t)/t→C) as t↓0. For example, feasibility follows with an insulating solid if every vertical column has a robust blocker and their robust lengths are bounded below; use the finite-β corrector in the preceding note with β equal to that lower bound, whose vertical field vanishes in pore. Alternatively the preceding O(t) bound itself gives feasibility in the closure by the same weak compactness argument.

Indeed the original form is (inf_{v∈ H}[|g_z+v_z|²+t|v_⊥|²]). A constrained trial gives the upper limit C. Take near-optimal trials with divided energy bounded; their weighted horizontal parts stay bounded and their vertical parts converge strongly to −g_z. Weak compactness and lower semicontinuity give a feasible limit and the reverse inequality. If K_z(1)>0, C≥K_z(1)>0 by the earlier comparison. The closure is intentional: this proof does not assert that the minimizer on a degenerate pore phase is the restriction of a globally smooth potential. For the zero-transverse-current definition include free transverse constants in (mathcal H) as before; use its corresponding, possibly different C.

The reciprocal flux view for this latter experiment is also useful. If there is at least one admissible unit-mean vertical flux with finite complementary energy, then exact affine pullback gives
     
     t R_zz(t) → inf_{j div-free, mean e_z} ∫ a⁻¹ |j_⊥|² .
     
This follows by taking the infimum of the nonnegative horizontal energy plus t times the vertical energy, and using a fixed near-minimizer before taking t↓0. For insulating material use flux supported in pore with a finite energy convention. When both representations have a finite nonzero severe-compression coefficient, the two limits are reciprocals. These views show what a small measurement should target: horizontal handoff between vertical segments or the horizontal energy of a certified flux, not just the existence of a through path.

## Finite graph: a uniform interpolation bracket with a measured gap

For any finite anisotropic voxel energy with vertical/horizontal edge groups and fixed affine loading, write
     
     F_G(t)=min_u [E_v(u)+t E_h(u)]
     
where each E is a weighted squared edge-drop norm, including prescribed affine shifts or boundary conditions. Let (H_G=min E_v), choose one vertical minimizer u₀, and let (C_G=min{E_h(u):E_v(u)=H_G}). Compute C_G by imposing the vertical optimal edge drops and contracting each vertical component's free common potential; retain the induced affine shifts in horizontal edges. If an entire vertical periodic column wraps, do not set its drops to zero: minimize that column's vertical energy first and retain its exact optimum. Connected components pinned by boundary Dirichlet data simply have fewer free potentials. These are separate constrained least-squares problems, not an assumption of homogeneity within unresolved physical pores.

Let (gamma) be the positive spectral gap of the vertical quadratic matrix on the orthogonal complement of its nullspace, and M_h an upper bound for the horizontal quadratic matrix. Then
     
     H_G + t C_G γ/(γ+t M_h) ≤ F_G(t) ≤ H_G+t C_G .
     
If the vertical quadratic term is identically zero on variations, all potentials can be minimized horizontally at once and the upper line is exact. For the general proof, decompose a variation away from u₀ into vertical nullspace plus its orthogonal part v. The vertical excess is ≥γ‖v‖². At the point with only the nullspace variation the horizontal drop norm is ≥sqrt(C_G). Adding v can reduce that norm by at most sqrt(M_h)‖v‖. Minimize
     
     γ y² + t (sqrt(C_G)−sqrt(M_h)y)_+²
     
over y≥0 to obtain the displayed lower bound. The upper is its vertical-minimizing trial. The inequality is sharp for general separated quadratic energies, e.g. one free potential with (E_v=γ u²), (E_h=(sqrt(C_G)−sqrt(M_h)u)^2).

For ordinary open vertical voxel paths with at most n vertices and edge weights at least w_min, the vertical positive gap is at least (4w_minsin²(pi/(2n))); full unpinned cycles have at least as much gap for the same n. This follows by comparison with the unweighted path spectral gap on each nontrivial component and minimizing over positive gaps. If boundary pinning changes the boundary condition, use the actual pinned component gap (e.g. the one-end-pinned chain may have a smaller constant). A conservative horizontal bound is twice the maximum weighted horizontal degree. Thus a modest graph calculation can tell when the contracted severe-compression predictor is reliable at the specified resolution. This is **not** uniform as voxel size tends to zero: a long resolved vertical component can make γ small. No continuum claim follows from evaluating a fixed unvalidated voxel graph.

## Replay

Run `python3 check.py | cmp - replay.txt` for the exact one-variable attaining example and a nontrivial contracted-chain comparison. This provides model-level checks, not separator test results or an apparatus interpretation.
