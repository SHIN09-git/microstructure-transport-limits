# Full transverse diffraction moments reduce the uniform rotation-axis count to four, except at zero Poisson ratio

Research draft, author checked; not peer reviewed and no experiment.

[Lionheart and Withers, Theorem 7.1 and discussion below](https://iopscience.iop.org/article/10.1088/0266-5611/31/4/045005) explicitly distinguish the single axial moment from a richer transverse ray tensor and raise using fewer rotations by exploiting more of the diffraction pattern. In the [axial-only equilibrium problem](https://github.com/SHIN09-git/microstructure-transport-limits/tree/8fe46cdafe426cb0123a91ec3dcbd56ccc58f114/eigenstrain-five-axes) exactly five fixed rotations were necessary for uniform stability. Here we use complete **transverse tensor ray moments** rather than choosing one scalar per rotation. The result is a continuum measurement-information theorem; actual extraction of all moments from a detector is an independent question.

## Setup and result

Take compactly supported symmetric div-free stress σ in a homogeneous isotropic elastic solid with known modulus and Poisson ratio −1<ν<1/2. Normalize by the known compliance scale so ε=σ−α(trσ)I, where α=ν/(1+ν). At each fixed rotation axis v the detector returns, for every ray direction θ perpendicular to v and every ray offset, the transverse tensor projection P_θ εP_θ integrated along the ray; P_θ=I−θθᵀ. Use full parallel-beam coverage and equivalent joint Fourier-slice L² error norms (the usual detector-offset half-derivative in each in-plane scalar Radon projection). A statement in these norms does not provide a finite experiment's noise or angular sampling result.

**Exactly four** rotation axes are necessary and sufficient for uniformly stable L² recovery if ν≠0. At ν=0 the exact minimum with full transverse moments is **five**. As ν→0, four-axis stability constants need not stay bounded.

## What one full transverse view says at a Fourier frequency

Let n=ξ/|ξ| and let a fixed v not parallel to n. For its admissible ray family there is a unique line θ parallel to n×v and perpendicular to ξ, with the signs equivalent. Fourier slice samples the strain on θ⊥, whose coordinates can be chosen as n and p, where p is v projected and normalized on n⊥. Since σ̂ n=0 by equilibrium, the n,p off-diagonal term vanishes in isotropic elasticity. The useful components of the transverse tensor at that frequency are therefore
```
ε_nn=−α tr σ̂,        ε_pp = pᵀσ̂ p−α tr σ̂.
```
At ν≠0, every nonaligned full view gives the trace and its own planar directional quadratic; at ν=0 it gives just the directional quadratic. This algebra takes place after the Fourier slice and does not require deforming the physical specimen. The measure-zero exactly aligned directions are handled by stability using the remaining nonaligned views; we do not assume the ill-defined p at alignment carries no full raw data. To check the error norm, at fixed v parameterize frequencies by ξ=η v+ω p_perp_to_ray and the in-plane ray angle; the Jacobian is |ω|, canceled in the raw-ray Parseval formula by a detector-offset half derivative. The field norms are therefore equivalent to integrating the squared projected matrix at ξ with ordinary Lebesgue frequency measure, excluding the measure-zero alignment.

In the nonzero-ν case two planar directional quadratics with known trace span the remaining trace-free plane precisely when their measurement lines are neither parallel nor perpendicular (double-angle phases). At ν=0 the required condition is three distinct planar lines: a real binary quadratic vanishing at three distinct projective directions is zero. These real spanning criteria apply equally to complex Fourier coefficients.

## Sufficient axes

If ν≠0, choose four axes such that every triple is linearly independent and the normals of planes spanned by any two **complementary** pairs of axes are not perpendicular. One explicit set, normalized individually, is
```
(1,0,0), (1,1,0), (1,1,1), (1,2,3).
```
Off alignment, if the planar projections fail to contain two nonparallel and nonperpendicular lines, all projections lie in a union of two perpendicular lines. Three cannot lie on one projected line because their original axes would then lie in the common plane spanned by n and that line. Hence the projections split 2+2, requiring n in the intersection of the planes of the complementary pairs. The projected lines of those two planes are perpendicular exactly when the plane normals are perpendicular, excluded by the design. At alignment with a single axis the other three projections are pairwise nonparallel by the triple independence, hence contain a good pair. Compactness now gives a uniform positive lower bound on the appropriate finite-dimensional normal matrix: near each alignment exclude that temporarily ill-defined view and use the stable remaining ones, and off neighborhoods use continuity. Invert at each frequency and use Plancherel.

At ν=0 choose five axes with every triple independent, for instance normalized (1,t,t²) at t=0,1,2,3,4. Off alignment at most two projections share a line, so at least three distinct directions exist. Near an alignment the other four have pairwise nonparallel projections at the limit. The same compactness and inversion give uniform stability.

## Necessary axes, even for smooth, traction-free stresses

There is no loss in taking distinct unoriented v lines; duplicate views add no information.

For three axes at ν≠0, let Π=span(v₁,v₂). Take n along the nonzero projection of v₃ on Π if it is nonzero, otherwise take generic n in Π. When all projected lines are defined, the first two coincide as lines, and the third is perpendicular to them (or, in the coplanar case, there are fewer lines). Exactly: if v₃ lies in Π with nonzero projection equal to itself, then n=v₃ and that third projection disappears. At such an alignment, choose a sequence of nearby n approaching from the direction that makes the disappearing projection tend to one of the other lines; this is possible because for n=n₀+t u+O(t²), u⊥n₀, the normal projection of the aligned v is asymptotic to a nonzero scalar times t u. If n instead aligns with v₁ or v₂, the other two project to perpendicular lines by the choice of n; again approach to align the disappearing projection with one. The limiting trace-free shear off-diagonal in this planar frame has no readout, and stresses with directions along the sequence are accordingly arbitrarily poorly seen. The two-or-fewer cases follow by adding views up to three, since a stable subfamily would make the enlarged family stable.

For four axes at ν=0, partition into two pairs and choose n on the intersection of their two spanned planes (or generic in their common plane if those planes coincide). Each pair then has parallel projected lines, hence there are at most two distinct lines. If n is aligned with one axis, select a nearby sequence so that the vanishing projection tends to its partner's projected line. The other pair still tends to a single line. Consequently the limiting planar quadratic operator cannot determine a symmetric two-dimensional tensor. The same applies to fewer than four views.

Finally, these near-blind frequencies create actual physical-admissible instability. First choose a nonaligned frequency direction n_k and a unit symmetric tensor S_k acting on n_k⊥ with combined axial ray-moment symbol as small as desired. For each fixed k form a compact smooth double-curl packet at frequency N n_k with leading stress ψ cos(N n_k·x)S_k, exactly equilibrated as in the linked proof. Let N→∞ at fixed k. Continuity of all view symbols at n_k, boundedness of the projections and Fourier concentration of the modulated fixed envelope transfer the small normalized symbol to the measured L² norm (similarly at −n_k). Then let k→∞. This yields true arbitrarily poor conditioning inside a bounded body with zero boundary traction; assigning compatible total strain zero and free eigenstrain −C⁻¹σ is again allowed. It does not assert exact nulls of compactly supported data for these axis counts.

## Limitations and check

The projection formula and counts are for homogeneous isotropic compliance and the full transverse tensor, not longitudinal-only or heterogeneous Bragg/diffraction models. Known equilibrium and full detector coverage are assumed; no assertion about grain statistics, absorption or realistic detector peak errors is made. Run `python3 check.py | cmp - replay.txt` for the exact integer-axis design conditions. No journal tier or priority is claimed.
