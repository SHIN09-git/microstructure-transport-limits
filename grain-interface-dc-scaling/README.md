# When brick-layer grain-size scaling is exact, and when identical cubes defeat it

Analytic note with author self-check, for steady scalar conduction and a zero-thickness normal-resistance interface. [Fleig (2000)](https://doi.org/10.1016/S0167-2738(00)00627-5) found non-brick current detours by finite elements; [Dezanneau et al. (2006)](https://doi.org/10.1016/j.ssi.2006.07.044) compared particular network microstructures with a brick layer. [Lipton and Vernescu (1996)](https://repository.lsu.edu/mathematics_pubs/789/) establish imperfect-interface variational principles. Two concrete contributions here are a necessary-and-sufficient DC affinity criterion and an exact continuum-certified staggered/unstaggered comparison with congruent grains and the same area-weighted normal statistics. This is not a challenge to the reported error for the models simulated in the cited papers, not a claim of priority, and not an impedance-arc or laboratory measurement.

## Setting and two limiting slopes

Let one periodic cell have volume V and its grains have bounded connected Lipschitz lifts, finitely many per period. Every grain has the same bulk conductivity σ>0. Each entire shared interface is partitioned into finitely many geometric faces of positive area A_e, with constant positive normal surface resistance rρ_e on each. Orient each edge e from its chosen representative grain to a lattice translate v_e of the receiving representative; n_e is the normal in that orientation (faces need only be piecewise smooth for the variational identity; the affinity test below is stated for planar faces).

For macroscopic flux q, the normalized effective directional resistivity is the complementary energy
     
     R_r[q]=inf_j V⁻¹[σ⁻¹∫_Y |j|²+r∑_e∫_face ρ_e(j·n_e)²] .
     
The infimum is over periodic divergence-free flux of mean q with common normal trace across interfaces in L², with insulating tangential-interface transport (no added surface current). It is the dual of the potential energy with conductance 1/(rρ_e) on jumps. The dimensional physical resistance coefficient r scales as 1/ℓ on a dimensionless cell when every grain and cell length is scaled by ℓ at fixed microscopic resistance per unit area. Comparison across different sintered microstructures or different boundary chemistry generally does not implement that scale change.

At r=0 the energy is σ⁻¹|q|². The right derivative is exactly
     
     B_0[q] = V⁻¹ ∑_e ∫_face ρ_e(q·n_e)² .
     
Indeed j=q is admissible and gives the upper line. The minimizing j_r converges to q in bulk L² as r↓0 by orthogonality to mean-zero perturbations, and its boundary trace energies are bounded by B_0. Normal trace continuity in H(div) fixes the weak L² boundary limit to q·n_e; lower semicontinuity then gives the matching derivative. More explicitly, the admissible trace space can be endowed with the graph norm of the closed normal trace operator; a facewise L² weak limit is also its distributional trace on the open pieces, hence agrees a.e. with the old one.

At r→∞ the slope becomes the face graph energy
     
     B_∞[q] = min_I V⁻¹∑_e (ρ_e/A_e) I_e²,
     Kirchhoff conservation at each grain,       ∑_e v_e I_e=V q .
     
Here I_e is the net oriented face flux. The mean relation follows by integrating each coordinate against div j=0 on the chosen bounded grain lifts; when a face is paired with its translate, the coordinate difference is exactly v_e. A facewise Jensen inequality proves the lower bound. Conversely every feasible I has a realizing divergence-free flux with trace I_e/A_e constant on each face: on each grain solve the Neumann Laplace problem with those data, compatible by Kirchhoff conservation, and glue the gradients by their equal normal fluxes. The same mean relation yields q. This exact graph limit is not an assumption of uniform potential within each grain at finite resistance.

In fact, let j_* minimize bulk energy among fluxes with the graph-minimizing face traces. It is well defined since the face flow minimizer is unique and liftable. Then
     
     R_r[q]=r B_∞[q]+V⁻¹σ⁻¹∫_Y |j_*|²+O_q(1/r).
     
For a proof, the trace space compatible with mean-zero flux is closed and admits a bounded L²-to-bulk-L² lifting by the same grainwise Neumann construction. Pairing traces as above shows that its constraints are just finitely many Kirchhoff and winding conditions. The squared trace norm, weighted by ρ, splits orthogonally about the minimum-energy trace. For any deviation g from that trace, the minimum-bulk-norm realizing flux changes linearly with g and by at most C‖g‖₂ (take the minimum-norm part of a bounded lift). Thus its bulk energy is ≥A(j_*)−C_q‖g‖₂; the trace cost increases by at least c r‖g‖₂². Minimize this quadratic lower bound; the trial j_* attains the upper line.

## An exact criterion, stronger than fitting a straight line

In a given load q, R_r[q] is concave as the infimum of affine functions of r, and either affine everywhere or strictly concave for r>0. For equality on any interval, its minimizer at an internal parameter also minimizes at both ends, by the equality case of concavity. Subtract their Euler equations in the common flux space: that flux minimizes the trace term and the bulk term separately. The unique bulk minimizer is j=q (by its mean); conversely that simultaneous minimizer yields an affine curve.

For planar faces, j=q has constant normal trace. Its face flows minimize the graph energy exactly when the graph Euler condition holds:
     
     ρ_e q·n_e = λ·v_e + φ_(receiver) − φ_(sender)    for all e .
     
This is the finite-dimensional Lagrange multiplier condition with conservation and mean constraints, valid whether or not the constraint rows are independent. It includes aligned bricks but is not merely equal grain size, equal grain shape, or identical grain boundary resistivity. The affine condition is experimentally falsifiable in the ideal self-similar scale series, but it cannot certify uniform chemistry if other effects change with scale.

## Same square or cubic grains, same normal fabric, unequal asymptotic and finite DC response

Take rectangular grains of width W and height h in 2D, two rows per period, with unit relative resistance ρ_e on every shared piece. The lower row is unshifted; shift the upper row by sW along x, 0≤s≤1, and repeat both. For 3D extrude every row by thickness h and copy it unchanged in every z-layer, introducing normal-resistive z-interfaces too. With W=h this has congruent cubes; grain volumes, shape, total boundary area, bulk σ, chemistry, and area-weighted normal tensor agree exactly with the aligned model. The changed overlap adjacency is not encoded by those statistics.

The dual winding-graph conductivity in x is
     
     K_Γ,x = W + (W²/h)s(1−s).
     
To check this, in a two-row period each vertical boundary is an x-winding self edge of area h in 2D. At a row join the two horizontal overlaps have lengths W(1−s), Ws with lattice shift differing by W. Minimize over the potential difference between row representatives: the weighted variance of x-shifts is W²s(1−s), adding W²s(1−s)/h after normalization. Orienting both joins upward also verifies explicitly that the x-y cross term vanishes: with row-potential gap d and macroscopic potential gradient ξ, their contributions complete the two squares in d−sW ξ_x and −d+sW ξ_x+2h ξ_y. Copying unchanged in z simply adds a separate z term. Hence B_∞[e_x]=1/K_Γ,x. The matched low-resistance slope is B_0[e_x]=1/W. At s=1/2 and W=h, stagger lowers the large-r resistivity slope by exactly 20% relative to aligned cubes. Large aspect ratios W/h allow an arbitrarily large ratio in the positive-slope comparison, in a different nonsquare shape family.

For a finite-resistance certificate set W=h=1 and s=1/2. The aligned answer is R_r[e_x]=σ⁻¹+r. On each staggered cube in local coordinates x,y∈[0,1], use j_z=0 and
     
     j_x=4/5+(4/5)min(x,1−x),
     j_y=(2y−1)(2/5) sgn(x−1/2).
     
It is divergence-free in distributions: j_x is continuous at the internal midplane; across that midplane the jump is only in tangential j_y. Its mean is e_x. The vertical interface normal magnitudes are 4/5. The two horizontal faces have identical outward profile −2/5 on the local left half and +2/5 on the right; a half-width staggering matches opposite outward profiles between adjoining rows. The z normal is zero. These match the graph-optimal traces. The bulk square norm is 16/15 and the boundary cost is 4/5, proving the strict two-sided bracket
     
     σ⁻¹+(4/5)r ≤ R_r^stagger[e_x] ≤ (16/15)σ⁻¹+(4/5)r .
     
At r=10/σ, the ratio R_r^aligned/R_r^stagger is at least 165/136>1.213. This is a continuum variational certificate at fixed finite resistance, not a limiting graph calculation alone. It concerns only the x direction. Real grain boundary films generally include capacitive, tangential, chemical and subgrain effects not modeled here.

## Replay

Run `python3 check.py | cmp - replay.txt`. The checker verifies the characteristic graph coefficients by exact rational two-row computations, the explicit flux energies and the finite ratio. No published impedance data or real grain images are reproduced.
