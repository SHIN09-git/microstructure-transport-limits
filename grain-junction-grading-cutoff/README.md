# Finite-width junction grading cuts off the weak-contact logarithm

Analytic note, author self-check, extending the [sharp planar-faced junction law](../grain-junction-weak-contact-curvature/README.md). The mechanism is an ideal prescribed reduction of normal contact resistance inside narrow face collars around junctions. It is not a claim that a real boundary has such a grade or that microscopy can read the cutoff without a model.

## Exact joint asymptotic

Use the same uniform bulk conductivity σ, fixed periodic planar-faced polycrystal of cell volume V, load q, and face constants ρ_f. For h>0 multiply ρ_f by a prescribed smooth face cutoff θ_{f,h} which vanishes within distance h of the edges and equals one beyond C_f h. Specifically construct it by shrinking each convex face polygon along its supporting lines by 2h and convolving its planar indicator with a fixed nonnegative smooth radial kernel at scale h. Faces can be taken convex; if one chooses to grade artificial subdivisions as well this is a new specified interface law, not a claim that the finite-h response is triangulation-invariant. Take h=0 to mean the sharp ungraded interface. The boundary collars have zero normal resistance in this model; they do not carry a separate tangential surface current.

Put s=σr and retain the original ungraded edge charges c_γ. Let (B_{0,h}[q]=V^{-1}∑∫ρ_f θ_{f,h}(q·n_f)^2). As s,h↓0 with no ordering imposed,
     
     R_(r,h)[q] = σ⁻¹|q|² + r B_(0,h)[q]
         − (σr²/(2πV)) ∑_γ |γ| c_γ² log(1/max(s,h)) + O_q(r²).
     
The bound is uniform for both small parameters on this fixed geometry. If h>0 is fixed and r↓0, the finite quadratic coefficient is instead the squared bulk dual norm of the graded linear functional, multiplied by σ/V. As h↓0 that coefficient grows exactly like the logarithm of 1/h. The linear term must be compared to (B_{0,h}), not to ungraded B_0; their O(h) difference multiplied by r can be larger than the quadratic correction. For the aligned and half-shifted unit cube stacks in the parent note, the faces normal to the x-load both consist of full unit squares. The chosen grade preserves exactly the factor (1−4h)² in their face area integral by convolution mass conservation, so their B_(0,h)[e_x] are identical. The divergent quadratic correction remains different: the graded staggered coefficient has the 1/π log cutoff, while the graded aligned coefficient is bounded as h↓0.

## Common variational reduction and a uniform lower trial

In the reduction from the sharp-interface note use
     
     L_h(v)=∑b_f∫θ_(f,h) v·n_f,  b_f=ρ_f q·n_f,
     B_h(v)=∑ρ_f∫θ_(f,h) |v·n_f|² .
     
The correction divided by σr²/V is (D(s,h)=sup_v[2L_h(v)−‖v‖²−sB_h(v)]). One may take the common domain of H(div) fluxes with all L² face traces, even where θ is zero; under the zero-penalty collar law the infimum interpretation suffices. The proof does not use coercivity of the unweighted trace norm.

In the disjoint tapered edge tubes of the sharp-interface proof, replace the inner radial cutoff by ε=K max(s,h), with K a sufficiently large fixed constant. The trial curl is zero inside that radius and, by choosing the tube taper smaller than local separation angles, wherever its face-normal trace is nonzero its face point is outside every grade collar. Indeed the radial distance to the carried edge is ≥ε and the distance to other edges of an incident face is at least a fixed positive multiple of the axial endpoint distance, which dominates the transverse tube radius. Thus (L_h=L_0) for this trial. Its bulk energy and linear pairing are the same logarithm as before, and sB_h≤C s/ε≤C. This provides the matching lower estimate uniformly.

## Upper bound when s is at least the collar size

Choose the surrogate tangential and normal smoothing at scale ε=K s, with inward tangential support farther than C_f h from all face edges. The difference between b_f θ_{f,h} and b_f times the surrogate's in-plane cutoff is supported in O(s) face collars. Pointwise its magnitude is bounded by a constant times sqrt(ρ_f θ_{f,h}): the surrogate is supported where θ_{f,h}=1, and elsewhere the difference is b_f θ_{f,h}. Hence the face pairing error is at most C√s sqrt(B_h(v)). The slab derivative estimate is unchanged, and is localized to edge tubes of volume O(s²). Use the solenoidal surrogate projection, its O(1) local energy inside those tubes, and complete squares against −‖v‖²−sB_h just as in the sharp-interface note. The surrogate bulk energy is the same edge-charge coefficient times log(1/s)+O(1), yielding the desired upper estimate without dividing by the vanishing θ in the collar.

## Upper bound when h is larger

Ignore the nonnegative sB_h penalty. The bulk dual norm of (L_h) is
     
     ⟨J_h,(-Δ)^−1 J_h⟩,    J_h=∑ b_f (∇_τθ_(f,h)×n_f) δ_f .
     
To justify this expression, compare with an arbitrarily thin normal smoothing of width η at fixed h: the slab error is bounded by C sqrt(η/h)‖v‖ because the in-plane derivative has squared integral O(1/h). The solenoidal representative of each smoothed functional has energy given by its curl source and the periodic Green kernel. The surface-only source J_h belongs to H^(-1); taking the normal mollifier to zero gives it in H^(-1) by strong continuity of translations (do so termwise for the finite face sum). This yields the asserted bulk dual formula, including for nonsmooth admissible v.

Now each inward-displaced edge term is smoothed by a planar (not three-dimensional) kernel at scale h. This still softens the Green singularity to ≤C/h uniformly: one bounded planar probability kernel on a disk of radius h integrates 1/|x−y| to at most C/h, uniformly even when x is on that plane. Away from axial gaps ≤C h the same kernel comparison 1/(4π gap)+O(h/gap²+1) applies, including pairs smoothed in different incident planes. Distinct edge endpoints have integrable interactions just as before. Thus the energy is the edge-charge coefficient times log(1/h)+O(1), proving the second upper bound.

For fixed h, smooth solenoidal fields are dense in the bulk space and are all admissible; any fixed smooth approximant to the bulk dual extremum pays a boundary penalty tending to zero with s. Therefore (D(s,h)→‖L_h‖^2_{bulk,*}) as s↓0 at fixed h. Positive boundary width regularizes the mathematical second derivative in this particular prescribed-grade law. It does not establish how a real rounded junction, finite bulk film, or finite tangential conductivity behaves.

## Replay

Run `python3 check.py | cmp - replay.txt`. It checks the cutoff algebra and exact staggered-cell prefactor; the cutoff widths in the script are illustrative dimensionless inputs, not experimental material parameters.
