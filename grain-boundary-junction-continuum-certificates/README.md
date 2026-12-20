# Certified continuum examples for the bulk-log junction crossover

Author-checked numerical certificate for the exact [continuous bulk-plus-arms-plus-core model](https://github.com/SHIN09-git/microstructure-transport-limits/blob/39997d2ffc704461c1a63aae47d7be7fb0ce148d/grain-boundary-junction-bulk-log/README.md). Not independently reviewed or fitted to measured material. This is for *perfect* interface continuity, not the separate Robin law. It supplies finite examples and a numerical stress test, not a proof of the asymptotic result.

Take λ=1, all σ_i=1, terminal values (1,0,−1), and ε=2^(−m). Compare bulk conductivities η=1/m (critical, τ=log 2) and η=1/m² (subcritical). Energies below are divided by √3 because the exact Cartesian change x=√3 X, y=Y uses rational reference coordinates. The two predicted **limit** values in this normalization are approximately 0.93648929 and 0.8; the finite critical examples remain above their asymptote. At identical m=20 geometry the positive continuum energy separation is rigorously greater than 0.19 from the two certified intervals. This is not the asymptotic difference and is not a ratio or claim of material performance.

## Why the intervals certify continuum values

In (X,Y) the outer and inner regular hexagons have exact dyadic vertices. Face j of the normalized-shape shell t has center t(c_x,c_y)/4 and tangent direction (t_x,t_y)/2, with integer coefficients listed in the script. The shell between consecutive homothetic hexagons splits into six trapezoids. On the three active faces, further split each by the lines at fixed tangential coordinate ±ε/2; the central rectangles are the actual arms and the flanks are bulk. In the inner hexagon all material is core. Every resulting convex subdomain is split by piecewise-linear submeshes sharing nodes and sides. Only first-ring collapsed triangles are skipped. The script checks positive areas and the exact outer area. Thus the finite-element trials are conforming on the actual geometry, not a voxelized substitute.

For conductivity σ the normalized energy matrix in reference coordinates is A=σ diag(1/3,1). The continuous piecewise-affine primal trial v has the exact prescribed voltages on every terminal edge. Its energy, rounded *up*, is a continuum upper bound.

For the lower bound use the stream trial ψ, also continuous piecewise affine. On each insulated outer boundary arc between terminals it is constant, but the constants can differ from arc to arc. Then j=−J∇ψ, with J a counterclockwise quarter-turn in reference coordinates, lies in H(div), is exactly divergence-free, and has zero flux through insulation. Its electrode currents are the differences of the adjacent arc constants. The dual inequality is

    E ≥ 2 Σ U_i (c_i−c_(i−1)) − ∫ jᵀA⁻¹ j.

The integral is a sum of positive triangle contributions with coefficient (1/σ) diag(1,3) for the gradient of ψ. This dual witness certifies a continuum lower bound independently of whether the algebraic dual minimization is accurate; only flux feasibility and the rounded energy evaluation are needed.

For both proofs the sparse solves propose nodal values in floating point, then round to integer multiples of 10^-9. Boundary equalities are enforced on those integers. Each triangle energy uses integer coordinate differences and exact rational σ, and is rounded *up* onto the 10^-12 grid before summation. The pairing uses exact rational arc values. Reported decimal intervals are rounded outwards once more. Thus reported bounds for a run depend on the algebraic witness but not an error model for floating point. In exact reference coordinates the determinant formula cancels the common coordinate scale. No PDE far-field or mesh-extrapolation premise is used.

## Replay

Requires Python 3 with NumPy and SciPy (checked with 2.3.5 and 1.17.0). Run OPENBLAS_NUM_THREADS=1 python3 check.py. Different sparse solvers may propose slightly different witnesses; each run certifies its own intervals and checks the m=20 thresholds exactly, so exact agreement to the last decimal is not required. replay.txt is the recorded run. Very deep cells eventually give poorly conditioned trial solves (e.g. a loose upper witness at m=25 in the explored mesh), so they are not included as verified thin-limit magnitude data.
