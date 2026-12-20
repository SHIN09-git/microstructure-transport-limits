# Anisotropic thin films: a flat material seam is enough to generate a junction logarithm

Analytic note, author self-check. It extends the [isotropic film junction formula](../grain-film-junction-two-signs/README.md). [Alali and Milton](https://doi.org/10.1016/j.jmps.2013.08.022) already cover first-order anisotropic thin interphases. Here the second-order charge appears even where the supporting physical film is flat and the only discontinuity is a lateral change of tensor. The film may contain more and less resistive principal directions than the host, with fixed uniform ellipticity.

## Data and formula

The host resistivity is σ⁻¹I. On the thickness-δ prism along each planar face f use resistivity σ⁻¹A_f, with A_f a fixed symmetric positive-definite matrix. It need not be above I. At junctions or seams the actual film may fill the O(δ²)-volume omitted by trimming in any uniformly elliptic manner, with ellipticity bounds independent of δ. Let B_f=A_f−I, (Pi_f=I−n_f n_f^T), and define the tangential vector u_f and signed normal scalar b_f by
     
     u_f = −[Π_f A_f Π_f|_(tangent)]⁻¹ Π_f B_f q,
     b_f = n_f·(A_f u_f+B_f q).
     
The local first-order density is
    
     m_f = q·B_f q − (Π_f B_f q)·[Π_f A_f Π_f|_(tangent)]⁻¹(Π_f B_f q).
     
For each physical edge γ orient it with a unit t_γ and let m_(fγ) be the face's outward co-normal. Define d_γ=∑_{f at γ} u_f·m_(fγ), and (c_γ=sum_{f 	ext{ at }gamma} b_f (n_f×m_{fγ})·t_gamma). With face areas denoted |f| to avoid confusion with the material matrices, the effective resistivity is
     
     R_δ[q] = σ⁻¹|q|² + δ/(σV) ∑_f |f| m_f
             + δ² log(1/δ)/(2πσV) ∑_γ |γ| (d_γ²−c_γ²) + O_q(δ²).
     
Changing the arbitrary orientation of a face changes both its normal and b_f signs, leaving all physical terms invariant. Artificial subdivisions where A_f is unchanged cancel their extra charges. A material change on a coplanar seam need not cancel them. The result requires no axis symmetry and is a scalar statement for any imposed q, not independent tensor fitting.

## Algebra and elliptic comparison

On disjoint trimmed prisms put U_δ=u_f and N_δ=b_f n_f, zero outside. Complete the square in the excess complementary energy relative to the constant q with (w=v-U_δ) where v is the admissible mean-zero solenoidal perturbation. The normalized excess before dividing by σV is exactly
     
     ∑_(prisms) volume · m_f
       + ‖w‖² + ∫_(prisms) w· B_f w + 2⟨N_δ,w⟩ .
     
The chosen u_f cancels the tangential linear term, leaving only b_f n_f. Let P_S project to mean-zero solenoidal fields and P_{G+0}=I−P_S be gradient-plus-constant projection. The minimizer of the part excluding the material term (int w·B_fw), under the correct constraint (P_{G+0}w=−P_{G+0}U_δ), is
     
     w_* = −P_{G+0} U_δ − P_S N_δ .
     
Its bulk contribution equals
     
     ‖P_{G+0}U_δ‖² − ‖P_S N_δ‖² − 2⟨N_δ,P_{G+0}U_δ⟩ .
     
The constants cost O(δ²). The [side-strip Green estimates in the scalar film proof](../grain-film-junction-two-signs/README.md) apply to arbitrary constant tangential vectors and normal scalars on each face: the div sources of U give the d charges, the curl sources of N give the c charges, and the mixed normal-gradient pairing is O(δ²). The film-local L² norm of w_* is O(δ), also over the omitted edge tubes. Those estimates use face geometry and constant strips, not the sign or isotropy of the material tensor.

It remains to justify evaluating the actual variational minimum at (v_*=U_δ+w_*), since B_f is not assumed nonnegative. The reference unweighted quadratic first variation vanishes on every solenoidal mean-zero test about w_*. The dropped material term contributes a linear residual of norm at most C‖w_*‖_{L²(film)}=O(δ). Changing to the actual junction filling changes that residual by at most (C‖q+v_*‖_{L²(edge tubes)}=O(δ)), and its value by O(δ²). The full functional's quadratic form about this trial is uniformly positive in the bulk L² norm since the host and all actual tensors are uniformly positive. Completing a square now bounds the possible gain by O(δ²). Thus the evaluation at the trial is two-sided, even with some negative B_f. This residual argument does not require monotonicity of the material perturbation, which would fail for mixed resistivities.

## A flat seam with a sign switch

Use a unit periodic cell with a flat sheet at y=0 split into x<1/2 and x>1/2 patches, hence two periodic seams parallel z. In the two patches take the selected component of A_f respectively 2 and 1/2 and other components 1.

* If the changed principal component is x and q=e_x, the tangent vectors have x components −1/2 and +1; b_f=0. Each seam has |d_γ|=3/2. The logarithmic coefficient is +9/(4πσ).
* If the changed principal component is y and q=e_y, the tangent adjustment is zero and the two b_f are +1 and −1/2. Each seam has |c_γ|=3/2. The logarithmic coefficient is −9/(4πσ).

No geometric bend, triple-line angle defect, or second bulk phase is needed; the change is in the direction of conductivity contrast inside a uniformly positive thin sheet. The first-order terms of those two examples are different (−1/4 and +1/4 after dividing by σ in a unit cell); the sign comparison concerns the quadratic log after subtracting the corresponding first-order term.

Run `python3 check.py | cmp - replay.txt` for exact rational local tensor and charge checks. No experimental interpretation or uniform extreme-contrast claim is made.
