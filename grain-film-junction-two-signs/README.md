# Finite films carry two junction logarithms, with opposite signs

Analytic note, author self-check. It continues the [uniform first-order finite-film comparison](../grain-finite-film-order-of-limits/README.md) and the [pure normal-interface edge-charge law](../grain-junction-weak-contact-curvature/README.md). [Alali and Milton](https://doi.org/10.1016/j.jmps.2013.08.022) already obtain first-order thin-interphase formulas. The second-order term here applies to the stated isotropic film in a uniform host with fixed planar-faced geometry. It is not a claim for chemistry-dependent boundaries, curved or evolving junctions, or experimental validation.

## Main result

Take a fixed periodic 3D polycrystal, cell volume V, uniform host conductivity σ, and the Euclidean δ/2 neighborhood of the face set as the film. Give it bulk isotropic conductivity σ/(1+t), with contrast parameter t in a fixed bounded interval of nonnegative values and film thickness δ→0. An independently prescribed zero-thickness layer is **not** added. Let α=t/(1+t). For a face f incident on line segment γ, let m_(fγ) be the co-normal pointing outward within the face across that edge. Choose one unit tangent t_γ along each physical line and set
     
     M_γ=∑_(f touching γ) m_(fγ),
     d_γ=q·M_γ,           c_γ=q·(M_γ×t_γ).
     
Faces are counted once and all actual overlapping collinear segments are grouped before summing; artificial subdivisions cancel in M. The curl charge c is the normal-interface edge charge for constant unit weights, up to the chosen edge orientation. Then
     
     R_δ[q]=σ⁻¹|q|²
       + δ/(σV) ∑_f A_f [ t(q·n_f)² + α |q−(q·n_f)n_f|² ]
       + δ² log(1/δ)/(2πσV) ∑_γ |γ| [ α² d_γ² − t² c_γ² ]
       + O_q(δ²).
     
Constants are uniform for t bounded above, on this fixed geometry. The log coefficient can have either sign, vanish through local balance, or cancel between distinct junctions. At equal 120° triple lines M_γ=0, so those lines have no leading log even if each interface is poorly conducting at a fixed finite contrast. A pure normal surface model retains only the negative term (with r=tδ/σ); the positive term occurs because the thin bulk film also modifies tangential currents.

For congruent staggered unit cubes with two rows per period and unit z thickness, each of the four T-lines has M equal to a signed unit y vector. For q=e_x only the negative term survives and its coefficient is −t²/(πσ). For q=e_y only the positive term survives and its coefficient is α²/(πσ). Aligned cubes have both terms zero. Their first-order film fabric is exactly matched. These are directional scalar variational statements; no boundary surface capacitance or device response is asserted.

## 1. Trim the films and perform a Hodge reduction

Trim each face by retreating its supporting lines by Cδ (C fixed sufficiently large), then take the thickness-δ normal prism over the trimmed face. Convex faces suffice; otherwise use a fixed triangulation, whose artificial overlaps/cuts remove only an O(δ²) volume. Choose C so these prisms are disjoint and are contained in the true film. The excluded true-film pieces lie in O(δ)-radius edge/vertex tubes and have volume O(δ²). Let χ denote the indicator of this disjoint reference film. Define piecewise volume fields N_δ and T_δ equal in each prism to, respectively, (n_f(q·n_f)) and (q−n_f(q·n_f)), and zero outside. They are pointwise orthogonal. Their squared norms equal the corresponding δ face sums up to O(δ²).

Work without volume or σ normalization temporarily. For a divergence-free mean-zero correction v, the reference complementary excess is (|v|²+t∫χ |q+v|²). Put (w=v+α T_δ) and use perpendicularity:
     
     excess = t‖N_δ‖²+α‖T_δ‖² + ‖w‖² + t∫χ |w|² +2t⟨N_δ,w⟩ .
     
Let P_S be the orthogonal projection onto periodic solenoidal mean-zero fields; write P_G for gradients and P_0 for constants. The constraint on w is ((P_G+P_0)w=α(P_G+P_0)T_δ). Dropping the nonnegative film-square term t∫χ|w|² gives the exact unweighted quadratic minimizer
     
     w_* = α(P_G+P_0)T_δ − t P_S N_δ .
     
The corresponding lower bound differs from the leading film term by
     
     α²‖(P_G+P_0)T_δ‖²−t²‖P_S N_δ‖²
        +2αt⟨N_δ,(P_G+P_0)T_δ⟩ .
     
The zero mode contributes only O_q(δ²). The trial (v_*=w_*−α T_δ) gives this same value up to O_q(δ²): the local projection estimates below show (int_{S_δ}|w_*|²=O_q(δ²)). Extending the trial from the trimmed film to the full film costs O_q(δ²) too, by that estimate and the excluded volume bound. Conversely the full-film quadratic at any v is at least the trimmed one. This sandwiches the actual full-film answer without a pointwise bound on an unknown minimizer.

## 2. Junction source energies and the mixed term

The distribution div T_δ is supported only on prism *side strips* over the parallel edges of trimmed faces (tangential T has no flux through the large faces). On a side strip its signed scalar density is −q·m_(fγ). Likewise curl N_δ is supported only on those side strips because N is normal to the large faces. Its vector density is ((q·n_f)(n_f×m_(fγ))). A side strip has cross-width δ and runs along its original line up to O(δ) parallel displacement and endpoint variation. Thus the leading line coefficients of these source measures are −δ d_γ and δ c_γ t_γ. Since (|P_G T_δ|²=langle div T_δ,(-Δ)^{-1} div T_δangle) and (|P_S N_δ|²=langle curl N_δ,(-Δ)^{-1} curl N_δangle),
     
     ‖P_G T_δ‖² = δ² log(1/δ)/(2π) ∑ |γ| d_γ² + O_q(δ²),
     ‖P_S N_δ‖² = δ² log(1/δ)/(2π) ∑ |γ| c_γ² + O_q(δ²).
     
To verify the coefficients, pair the side strips using the periodic Green kernel (1/(4π|x-y|)) plus a smooth part near zero. For pairs on the same original line, outside axial separations Cδ, replace the kernel by its line value plus O(δ/|x−y|²), giving O(δ²) integrated error and the factor (2/(4π)) from the two directions along the line. In the short axial strip, for a fixed transverse coordinate on the second strip, integrate first the axial coordinate and width coordinate on the first strip: they span a planar area O(δ²), and the integral of |x−y|⁻¹ over it is O(δ) uniformly in y. The remaining width integral adds O(δ), hence O(δ²) per unit edge length. At noncoincident endpoints distances grow at least as c(u+v) in outward edge arclengths (opposite collinear rays included); the resulting integral is bounded after taking the two widths into account. Grouping along each matching line before squaring accounts for all incidence signs.

For clarity the two further estimates used in the sandwich are:
     
* **Film-local projection energy.** Each projected field is a gradient-kernel integral of a side strip. At distance d≥Cδ from the original strip line segment it is O_q(δ/d+δ), by axial integration of |x−y|⁻². In an O(δ) tube about that segment, its absolute value is bounded by C[1+log_+(δ/d_plane)] almost everywhere, where d_plane is distance to the strip's supporting plane: integrate the same kernel first along the long direction, then across width δ. This logarithm has squared volume integral O(δ²) over a tube, uniformly including endpoints. Away from tubes, in the full δ film the area within distance u of any line per face is O(u), hence the square bound integrates to O(δ³ ∫_δ^1 du/u² + δ³)=O(δ²). Together these prove (int_{S_δ} (|P_GT_δ|²+|P_SN_δ|²)=O_q(δ²)).
* **No logarithmic cross term.** In (langle N_δ,P_GT_δangle), the part within O(δ) of all edges is O_q(δ²) by the preceding local bound and the volume of that region. Farther away, replace a side strip by δ times its original line in the gradient kernel. The field error is O_q(δ²/d²+δ²), from the normal/parallel displacements and endpoint changes, and integrates over the films to O_q(δ²). For a line incident to the integration face, its leading line-gradient field has zero component normal to that face at height zero: both radial and axial directions lie in the face. At height ≤δ/2 the normal component is O_q(δ²/d²+δ), again integrable at O(δ²) over films. For a nonincident line, the face integral of inverse distance to it is finite: up to a positive separated part it only meets the face at isolated endpoints, after conforming subdivision. Its contribution is therefore O(δ²). This proves the claimed cross estimate without assuming a symmetry of the global tessellation.

Combining the projection norms with the Hodge sandwich gives the stated normalized asymptotic. The relative sign is important: cancelling the divergence of an ideal tangential correction costs energy (positive log), while relaxing a normal flux through a solenoidal detour saves energy (negative log).

## Replay and limits

Run `python3 check.py | cmp - replay.txt` to verify the incidence and charge coefficients for the matched cubic stacks and the local quadratic identity. The proof is for fixed geometry and bounded film contrast t, not uniform as t→∞; the [first-order joint theorem](../grain-finite-film-order-of-limits/README.md) has a different range. No actual thickness, material ranking, fabrication tolerance, or external research priority is inferred.
