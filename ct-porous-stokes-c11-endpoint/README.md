# The C¹,¹ endpoint for phase-image uncertainty of Stokes pore mobility

Research stage, author-side self-check. In the exact no-slip Stokes pore model of [the preceding package](../ct-porous-channel-stokes-imaging/README.md), assume a fixed registered, uniformly separated stack of fluid graphs, now with only uniform C¹,¹ geometry. The tangential mobility ambiguity is sharply Θ(Q⁻³) for the specified phase Fourier data and Θ((log(1/δ))⁻³/²) for a fixed known Gaussian blur with additive L² error δ. This closes the integer endpoint for this graph-stack class; the earlier sine waves already provide the lower bound. It is not a general theorem for arbitrary pores of positive reach or a physical validation.

## 1. Uniform Zygmund wall shear in the Stokes model

We show that the gradient trace of the no-slip velocity, expressed in horizontal graph coordinates, has a bounded second difference C|h|. This is an endpoint trace estimate, **not** an assertion that the trace gradient is Lipschitz.

Use local charts flattening a wall by vertical shear, so that DΦ=F and det F=1. In the half-ball coordinates the pulled-back velocity U uses direct composition (not the Piola velocity), and pressure is P. The weak equations have viscosity form
```
a_F(U,φ)= μ integral (DU F⁻¹):(Dφ F⁻¹),
D_F U = tr(DU F⁻¹)=0,
a_F(U,φ) − integral P D_F φ = integral e·φ.
```
Both operators are Lipschitz in the flattened chart, and U=0 on the flat wall. The solution has uniformly bounded C^{1,α} velocity and C^α pressure on smaller physical charts, for any fixed α∈(0,1), which is a non-endpoint Stokes boundary estimate. One route using [Choi–Dong, Theorem 1.4(b) and Remark 1.5](https://arxiv.org/pdf/1805.02506#page=3) is to localize in **physical** capped C¹,¹ charts. Start with the uniform Stokes H¹/L² energy and pressure bound (use the fixed reference strip and its Piola inf-sup estimate). A first cutoff gives an L² body force and H¹ divergence data; in three dimensions write the body force as divergence of a W¹,² tensor and use W¹,6 solvability, so the smaller-chart velocity is C^{0,α} and gradient and pressure are L⁶. A second cutoff gives an L⁶ body force representable as divergence of a W¹,⁶ tensor, and C^α divergence, giving the advertised C^{1,α}/C^α estimate with α=1/2, which is enough here. Uniform cap domains may be obtained by mapping a fixed smooth cap with a flat wall patch through the local shear, and pressure constants are fixed per connected layer. The divergence lifting and W¹,p estimate are the usual Stokes estimates (see Choi–Dong Corollary 1.8). In particular this argument does not assume that arbitrary curved pressure terms can be dropped after flattening.

Freeze F at a fixed boundary point to F₀. For each dyadic r in that chart let v_r,p_r solve the constant frozen Stokes system on the half-ball with the same body force and the following Dirichlet trace. Prescribing the full trace U would not in general be compatible with the **frozen** divergence; indeed D₀U=(D₀−D_F)U where D₀=tr(D·F₀⁻¹), so its total integral is O(r⁴) in three dimensions. Correct it by a smooth b_r supported near the curved hemisphere, zero near the flat disk, with matching integrated frozen divergence. To construct b_r scale one fixed smooth bump with nonzero outflow on the round cap by F₀ and choose its amplitude O(r²): its frozen divergence integral scales as its amplitude times r². Then ||b_r||∞≤Cr² and ||Db_r||∞≤Cr. Prescribe v_r=U−b_r on the half-ball boundary. The integral compatibility now holds, and v_r=0 on the flat wall.

Put W=U−v_r. Subtract the two weak equations in the **frozen** form:
```
a₀(W,φ) − integral (P−p_r) D₀φ
  =(a₀−a_F)(U,φ) + integral P (D_F−D₀)φ,
D₀W=(D₀−D_F)U .
```
Here a₀=a_{F₀}; pressure constants do not affect the equation for zero-trace tests because both divergence operators have zero integral (for the shear this is the Piola identity). The mismatch terms contain a matrix difference O(r) in sup norm. Apply the scaled mixed energy/inf-sup estimate in the half-ball to W−b_r, which has zero trace and compatible mean-zero residual divergence. Its data are O(r) in normalized L², yielding
```
||DW||_{L²,av}+||P−p_r−constant||_{L²,av} ≤ C r,
||W||_{L²,av} ≤ C r² .
```
The affine F₀ maps the domain to an ellipsoidal half-ball with uniform character, so all frozen divergence and extension constants are controlled. This pressure estimate is essential for comparing frozen solutions; a scalar Dirichlet comparison by itself would not establish it.

Scale the equations to unit radius (use W/r for velocity). The divergence data and the divergence-form force tensor on the right are O(r) in C^α, since the pulled-back F−F₀ is Lipschitz and U,P have the noted non-endpoint regularity. The constant-coefficient local flat-wall Schauder estimate for divergence-form force and nonzero divergence data ([Choi–Dong, Theorem 5.3(b) and its quantitative proof](https://arxiv.org/pdf/1803.05560#page=28)) now gives ||DU−Dv_r||∞≤Cr on a fixed smaller half-ball, up to the flat trace. This uses the zero flat trace of W, without imposing zero divergence on W.

Differences v_r−v_{r/2} solve the same homogeneous frozen Stokes equations with zero data on the flat wall. Their average gradient and pressure-modulo-constant norms are O(r) by the two mixed estimates. Higher-order constant-coefficient flat-wall estimates (or repeated tangential differentiations followed by the normal Stokes equations and divergence equation) give a third-derivative bound C/r on a smaller half-ball. Apply the [elliptic endpoint telescoping argument](../ct-stacked-c11-endpoint-imaging/README.md): for horizontal difference t keep radii down to a fixed multiple of |t|, sum their C|t|²/r second differences of velocity gradients, and replace the final frozen gradients by the true trace with error O(|t|). The result is a uniform Zygmund trace. Mapping gradients back multiplies by Lipschitz factors, so μ|∂_n u|² is Zygmund on each horizontal graph. The bounded-Zygmund product rule and its short proof are in the preceding endpoint note.

## 2. Endpoint variational and imaging estimate

The graph-moment inverse gives displacement of size O(Q⁻²), gradient O(Q⁻¹), and bounded second derivatives for C¹,¹ graphs with equal observed low modes (or after choosing Q∼√log(1/δ) with the small Gaussian deblurring prefactor). Use the same width-h=1/Q comparison as before. Its DV is O(h) and D²V can be O(1); this latter term cannot simply be considered small. Instead the zero-wall velocity Hardy inequality multiplies the D²V term of the Piola gradient by h, giving O(h) form perturbation and O(h³) quadratic remainder on support O(h). The no-slip shape derivative pairs the displacement with μ|∂_n u|². Since this density is Zygmund, its smooth high-pass remainder is O(Q⁻¹) by the even-filter second difference, hence its pairing with unknown height is O(Q⁻³). The low-pass part is observed as in the previous moment argument. This yields the uniform tensor upper bound. The previous same-view pair with amplitude κ/m² has uniformly positive reach and the matching no-slip Stokes lower bound; no new physical approximation is needed.

## Replay and limits

Run `python3 check.py | cmp - replay.txt` and `sha256sum -c SHA256SUMS`. The lightweight check evaluates the exact two half-space Stokes mode energies and the dyadic summation; the endpoint proof is analytic. The model assumes genuine no-slip, fixed positive thickness and gaps, fixed fluid viscosity, and known graph registration. It is not a claim for near-touching throats, slip, moving wetting fronts, turbulence, or actual device noise. No priority or publication-tier claim is made.
