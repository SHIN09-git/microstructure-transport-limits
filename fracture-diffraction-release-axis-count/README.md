# Even for a prescribed crack advance, fewer than five axial views cannot stably determine all-mode elastic release

Author-checked theory draft; not independently reviewed and not an experimental fracture claim.

The [uniform axial-stress theorem](https://github.com/SHIN09-git/microstructure-transport-limits/tree/8fe46cdafe426cb0123a91ec3dcbd56ccc58f114/eigenstrain-five-axes) requires five resolved axial strain channels for full equilibrium stress. The [frozen-eigenstrain release theorem](https://github.com/SHIN09-git/microstructure-transport-limits/tree/7b5e5cecd82928ed642824881e3ef38c904bf67b/fracture-frozen-eigenstrain-release) needs current stress but only yields a scalar bulk energy drop for a fixed proposed advance. Could that smaller output avoid the five-axis burden? In the unrestricted equilibrated stress class, **not for a uniform all-mode estimate**. We also give a distinct four-axis positive result if the virtual increments are restricted to normal opening only. This compares resolved axial volume fields, not the raw angular design or equipment in a finite diffraction experiment.

## Setup and result

Use known constant positive elasticity C, compactly supported or traction-free symmetric divergence-free old stress, and a fixed traction-free virtual extension that includes an open flat surface patch with normal n. The examples fit in an interior prism straddling a subpatch, disjoint from the old crack or specimen boundary. The prescribed advance is all-mode: arbitrary smooth displacement jumps compactly supported in that subpatch are admissible. Keep eigenstrain fixed for that advance, and choose the conventional quotient or outer boundary constraints making the extended elastic increment problem coercive. Let D be the relaxation energy release, excluding fracture surface energy, and let y_j=v_jᵀ(C⁻¹σ)v_j be the resolved axial scalar fields in L².

There is a five-axis design for which sqrt(2D) has a uniform Lipschitz estimate against data differences: combine full-stress inversion with the elastic dual norm. For **every** set of at most four fixed scalar axes there exist perfectly equilibrated stresses with vanishing measured norms but a release bounded away from zero. The mechanism is either an invisible polarized short-wavelength load or a tangential hidden boundary layer. Thus even the scalar target sqrt(2D) cannot be continuously bounded by such field data across this unrestricted class. There is no claim of an exact invisible finite-norm stress with the indicated nonzero release; the distinction between exact uniqueness and uniform recovery matters.

## Proof by two kinds of invisible singular stress

As in the [five-axis theorem](https://github.com/SHIN09-git/microstructure-transport-limits/tree/8fe46cdafe426cb0123a91ec3dcbd56ccc58f114/eigenstrain-five-axes), some nonzero singular symmetric S lies in the kernel of the at most four scalar observations on a constant stress matrix (dimension at least two; determinant is odd on a kernel circle). Consider its column S n.

**Case 1: S n≠0.** Choose a unit ξ with Sξ=0. Its tangential projection onto the extension plane is nonzero, since ξ parallel to n would give S n=0. A compact double-curl stress packet as in the five-axis proof, now multiplied by sqrt(N), has leading term sqrt(N) ψ(x) cos(N ξ·x) S with error O(N^(-1/2)) in L² and pointwise on the plane (fixed smooth envelope). The resolved observations are O(N^(-1/2)). Test the release functional by adding an increment on one crack side with jump
```
[v_N](x_T)=N^(-1/2) χ(x_T)(S n) cos(N ξ_T·x_T),
```
where χ has support in the subpatch and can be chosen nonnegative with ψχ positive there. Extend it into that side with a smooth taper on normal depth 1/N, leaving exterior and old crack unchanged. Its elastic increment norm is bounded: gradients are O(sqrt N) over a layer of thickness 1/N. Its pairing against the current extension traction tends, up to chosen sign, to (1/2)|S n|² ∫ψχ>0 by averaging cos² on the plane, while error in the stress pairing tends to zero. Thus the dual norm of the relaxation residual, and hence sqrt(2D), is bounded below. A constant phase from the plane location can be absorbed into the cosine.

**Case 2: S n=0.** Use flat coordinates n=e_z and regard S as a nonzero symmetric matrix on the tangent plane. Choose scalar smooth compact supports φ(x_T) in the subpatch and b(z/h) across the plane, with b(0)≠0 and ∫b=0. Let B′=b be the compactly supported primitive. The following symmetric field is exactly divergence-free:
```
σ_TT = h^(-1) b'(z/h) φ(x_T) S,
σ_Tn = −b(z/h) S grad_T φ,
σ_nn = h B(z/h) div_T(S grad_T φ).
```
Indeed the normal derivative of σ_Tn cancels the tangential divergence of σ_TT, and the normal derivative of σ_nn cancels the tangential divergence of σ_nT. The leading tangent block is exactly invisible to every chosen axial channel, and the other observed fields have L² size O(sqrt h). Yet at z=0 the traction has a tangential component −b(0)S grad φ, which can be chosen nonzero. Test it with one fixed finite-energy increment whose jump follows that field on the subpatch. Its work is bounded away from zero, so release stays bounded below. This case is why merely putting the finite-dimensional stress kernel entirely tangent to the tested crack does not buy all-mode **stable traction** recovery: the sharp tangential layer can carry a finite extension shear with arbitrarily small volume readout.

Both constructed old stresses are compatible with free choice of static eigenstrain and u=0 (choose eigenstrain −C⁻¹σ); they are exactly equilibrated, supported away from the old faces, and introduce no body or boundary force. The closed-crack-contact datum is not an issue here because the virtual advance is stipulated traction-free. This proof needs no alteration of a physical crack toughness. If one separately bounds the old L² stress, scaling the two constructions by N^(-1/2) or sqrt h still rules out a uniform Hölder exponent greater than 1/2 for the square-root release from these data: measurements are then O(N⁻¹) or O(h), respectively, and the square-root release is bounded below by c N^(-1/2) or c sqrt h. A finer upper rate under such a prior is not proved.

## Opening-only virtual increments can be easier

For isotropic Lamé constants μ>0 and λ>0, choose tangential orthonormal t₁,t₂ and four directions
```
v_{j,±}=sqrt(u) t_j ± sqrt(1−u) n,   j=1,2,
2(1−u)/u=(2μ+λ)/λ.
```
The difference of each pair of axial fields measures ε_(t_j n); their pair averages are u ε_(t_j t_j)+(1−u) ε_nn. The sum of the two averages multiplied by λ/u is exactly σ_nn, and the two shears are 2μ ε_(t_j n). Hence all of σn, although generally not σ, is observed as an L² volume vector.

Restrict the proposed extension's incremental jumps to the normal-direction component, so only σ_nn's traction is tested. The vector r=σn is divergence-free since n is constant. Its normal trace pairs with the scalar jump of v·n, and by the equilibrium integration by parts its action has bound ||r||₂ ||grad(v·n)||₂. Under the usual fixed-slit Korn bound for the increment space this is controlled by the elastic norm. Thus observed σn gives a uniform Lipschitz bound for the **opening-only** dual release, or for its convex-contact counterpart under known gap. This is a restriction of the virtual space, not a claim that a nominal Mode I experiment never has mixed-mode relaxation; no optimal axis count is asserted for the restricted functional. The lamé-sign assumption is used in this explicit four-axis design.

Run `python3 check.py | cmp - replay.txt` with SymPy for the exact divergence cancellations and four-axis opening calibration. No measured fracture surface, released specimen or experimental validation is asserted.
