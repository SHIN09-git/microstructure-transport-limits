# Grain-junction edge charges determine the first nonlinear small-resistance term

Analytic note, author self-check. Uses the [DC imperfect-interface model and exact affinity criterion](../grain-interface-dc-scaling/README.md), based on the complementary variational method of [Lipton and Vernescu](https://repository.lsu.edu/mathematics_pubs/789/). [Fleig](https://doi.org/10.1016/S0167-2738(00)00627-5) identified non-brick current detours numerically. We compute the leading singular correction for a fixed planar-faced 3D tessellation. There is no inferred capacitance, material measurement, priority, or uniform limit through changing grain geometry.

## Logarithmic term and a local criterion

Let Y be a periodic 3D cell of volume V, with uniform scalar bulk conductivity σ and normal resistance rρ_f on every planar face f. The geometry is fixed and finite polyhedral, with positive fixed face weights. Shared faces are counted once; triangulating a face leaves the result unchanged. For mean flux q let b_f=ρ_f(q·n_f). Orient the edge boundary of each face by n_f, and group all matching physical segments γ on the torus into a common edge contribution. In any chosen unit direction t_γ along γ define its scalar charge c_γ=∑ signed b_f, the signs comparing the face orientation to t_γ. Then
     
     R_r[q] = σ⁻¹|q|² + r B_0[q]
              − (σ r²/(2πV)) log(1/(σr)) ∑_γ |γ| c_γ² + O_q(r²)
     
as r↓0 in fixed cell coordinates; changing the constant inside the logarithm merely changes the O(r²) term. The film model remains the same zero-thickness normal-resistance model. If all edge charges vanish, the entire response is exactly affine in r (not just to this order); otherwise the strictly concave curve has a logarithmically growing second-order deficit. This detects a local junction cancellation missed by the normal fabric B_0 alone.

For the congruent staggered unit cubes of the preceding note, take q=e_x and unit face weights. The horizontal and z-normal faces contribute b_f=0. The two shifted rows give four vertical T-junction lines per period, each of unit z-length with signed charge ±1. Since V=2, the second-order coefficient is σ/π in the x-direction:
     
     R^stagger_r[e_x] = σ⁻¹ + r − (σ/π) r² log(1/(σr)) + O(r²).
     
In aligned cubes the charges cancel at each line and the exact answer is σ⁻¹+r. These cubes have the same bulk, grain geometry and B_0; they differ even in the nonanalytic weak-resistance term.

## Reduction to a junction functional

Write a flux as q−σr v with v periodic, divergence-free and mean zero. Normalize no integrals until the end. Let L(v)=∑_f b_f∫_f v·n_f, B(v)=∑∫ρ_f(v·n_f)² and use s=σr. Direct expansion of the quadratic energy gives
     
     R_r[q] = σ⁻¹|q|²+r B_0[q]−σr²/V · sup_v [2L(v)−‖v‖²−sB(v)].
     
For smooth v=curl A, Stokes on each face yields L(v)=∑ c_γ∫_γ A·t_γ. The local formula below is proved directly on the H(div), L²-face-trace space, so it does not assume density of globally smooth vector fields in that graph norm.

## Upper bound with controlled smoothing error

Fix ε comparable to s. For each convex polygonal face choose a parallel inward face cut by retreating its supporting lines by 2ε, then convolve its indicator tangentially by a smooth nonnegative mollifier of radius ε. This gives θ_{f,ε} supported inside the face, equal to one except in a Cε edge collar, and |∇_τθ|≤C/ε. If required first triangulate into a fixed finite family; artificial edges carry opposite contributions. Average the weighted normal flux across a slab of thickness O(ε) using a smooth normal mollifier η_ε. Call the resulting volume functional L_ε(v)=⟨F_ε,v⟩, where F_ε is the sum of the b_f n_f θ_{f,ε}η_ε volume fields. For admissible v,
     
     |L(v)−L_ε(v)| ≤ C‖v‖_(W_ε) + C√ε‖v·n‖_(surface collars),
     
where W_ε is a union of O(ε)-radius edge tubes of total volume O(ε²). The surface-collar error uses the bounded L² normal trace on a set of area O(ε). The slab error follows from div v=0: the normal derivative of the in-plane pairing with θ is the tangential flux paired with ∇_τ θ in distributions, with possible sign depending on convention. The pairing is an absolutely continuous function of height and its value at zero equals the normal trace pairing. After integrating across the slab only the collar gradient enters, whose volume L² norm is O(1). This proves the estimate also for nonsmooth fluxes.

Let J_ε=curl F_ε, a mean-zero divergence-free field. It is a sum of inward-edge line measures with their oriented tangents, smoothed tangentially and normally at scale ε. The zero-mean solenoidal projection of F_ε is (v_ε=curl(-Δ)^{-1}J_ε), and
     
     ‖v_ε‖² = ⟨J_ε,(-Δ)^{-1}J_ε⟩
             = [∑ |γ| c_γ²/(2π)] log(1/ε)+O(1).
     
Here is the local kernel justification for the coefficient. The periodic Green kernel is 1/(4π|z|)+a bounded smooth correction near zero. In pairings of terms attached to the same original straight edge, away from |t−u|≤Cε, the softened kernel is 1/(4π|t−u|)+O(ε/|t−u|²+1). Integrate both signs of t−u to get edge length times log(1/ε)/(2π). The short strip is uniformly O(1) after integration because the mollified kernel is ≤C/ε there. The inward parallel displacements and endpoint changes are O(ε), giving only bounded error. Pairings at distinct edges with a common endpoint are bounded by integrability of 1/(t+u) for outward arclengths t,u≥0 and fixed nonzero angular separation (opposite collinear rays are included). Disjoint nonmeeting edges have positive separation. Grouping coincident segments combines their oriented coefficients before squaring. The same line integration on the gradient Green kernel gives ‖v_ε‖_∞≤C/ε: the smoothed singularity is bounded by C/(ε+dist)², and its integral along any fixed finite straight segment is ≤C/ε.

Now (2L_ε(v)−‖v‖²=‖v_ε‖²−‖v−v_ε‖²). In the smoothing error, use ‖v‖_(W_ε)≤‖v−v_ε‖+‖v_ε‖_(W_ε) and the last local norm is O(1) by the volume and sup bounds. Absorb all linear error terms by the negative bulk-square distance and by −sB(v), choosing ε=s and using positive fixed ρ_f. This yields the upper bound with only O(1) slack in the supremum, not an error of size sqrt(log).

## Lower bound by disjoint edge tubes

Around each straight edge choose a local tube with cross-section outer radius R(z), equal to a small fixed radius away from endpoints and tapered proportionally to the distance to either endpoint there. Finite polyhedral angles allow all tubes to be disjoint and to meet only that edge's incident faces. With z the axial coordinate, r_perp transverse distance, put
     
     A_γ = (c_γ t_γ/(2π)) log^+[R(z)/max(r_perp,ε)] .
     
It is continuous across its cutoffs and lies in H¹ for each ε>0. The curl sees only transverse derivatives because the potential is parallel to the edge; axial taper costs no curl energy. The flux v=curl ∑ A_γ has zero mean and is admissible. Its bulk norm equals (sum c_γ²/(2π)int_γ log^+(R(z)/ε),dz). The junction linear pairing equals the same quantity by Stokes (or direct facewise integration of the tangential weak derivative). The penalty εB(v) is O(1), since on each incident planar face a radial 1/t trace integrated in squared norm from ε to R costs at most C/ε per unit edge length. Finally (int_γlog^+(R(z)/ε),dz=|γ|log(1/ε)+O(1)) because log distance from an endpoint is integrable. Substitution proves the matching lower bound.

## Zero-charge case and scope

If c_γ=0 on every edge, the distribution F=∑ b_f n_f δ_f has curl zero by Stokes. Its Fourier decomposition on the torus is a constant plus a gradient; the potential after removing the constant belongs to L² because each planar measure belongs to H^(−1/2−η) for any η>0 by the trace theorem, and any fixed η<1/2 suffices. Inside each connected grain lift the potential is affine with the same gradient cancelling the constant. Its jumps across interfaces are b_f, so those affine functions yield exactly the lattice-winding plus grain-potential cochain in the preceding note. This proves affinity for all r without extending Stokes on lines to arbitrary unsmoothed fluxes.

The calculation assumes fixed finite planar-faced geometry and positive weights—not rough fractal interfaces, curved faces with varying b_f, tangential film conduction, or a shrinking junction system. Run `python3 check.py | cmp - replay.txt` for the staggered edge-charge count and an exact radial-energy normalization check. No PDE data are claimed.
