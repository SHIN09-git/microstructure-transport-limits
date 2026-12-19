# Three-dimensional Stokes graph channels from two low phase Fourier bands

Author-side self-checked research note, not peer reviewed. The unknown is a genuinely two-dimensionally corrugated wall (often inducing non-unidirectional Stokes flow), not a one-dimensional slit. For a bounded-curvature two-graph channel, a full tangential Fourier square at each of two fixed vertical frequencies constrains the **full** permeability matrix. For sufficiently small slopes, ideal low-band error has the sharp N⁻³ order and total Euclidean reading noise enters linearly. The stronger hypotheses, model setting and numerical endpoint work required for instruments are explicit. Companion: [one-coordinate slit case](../stokes-sharp-slit-fourier-observations/README.md), where no small slope assumption is needed.

## 1. Observations and bounds

Use a unit periodic cell and let the pore be between smooth periodic graphs g(x₁,x₂)∈[−1/8,1/8] and h(x₁,x₂)∈[3/8,5/8] in the vertical coordinate. Assume fixed Hessian norm bounds ≤M. In this normalization the pore is away from the periodic vertical seam and has aperture between 1/4 and 3/4. Its no-slip Stokes permeability matrix is K; the normal force is the gradient of the single-valued slit coordinate, so K e_z=0. Horizontal off-diagonals are allowed. Let N be a positive integer, and observe the registered phase Fourier coefficients with |n|∞<N in the horizontal plane for n_z=0 and n_z=1. The vertical integration gives the horizontal Fourier coefficients of
```
T=h−g,             C=exp(−2π i(g+h)/2) sin(π(h−g))/π .
```
This is a projection/few-vertical-modes assumption, not point sampling or magnitude-only diffraction. Let ε be an upper bound on the error in the **total Euclidean norm of this coefficient vector**, or e∞ a uniform complex coefficient error bound.

1. For each 0<θ<1, without a small slope hypothesis, compatible graphs have
```
||K₁−K₀|| ≤ C_(M,θ)[N^(−2−θ)+ε]
```
under total Euclidean errors, or C_(M,θ)[N^(−2−θ)+e∞ N^(1−θ)] under per-coefficient errors.
2. If both graph slopes are no larger than a sufficiently small uniform constant η_* (the proof identifies its dependence on the uniform boundary-estimate constants), the sharper bound is
```
||K₁−K₀|| ≤ C_M [N^(−3)+ε]
```
or C_M [N^(−3)+e∞ √log(2+N)] for per-coefficient errors.
3. Exact data still admit an ambiguity at least c_M N⁻³ by the [explicit one-coordinate sinusoidal pair](../stokes-smooth-fourier-indistinguishability/README.md), which satisfies any fixed positive slope and curvature upper bounds after choosing its amplitude constant small enough. Also a constant wall shift gives ambiguity at least c ε in the Euclidean error model for small ε (only the zero horizontal mode in each band changes). Thus part 2 is sharp in order for this noise norm. We do not claim the logarithmic factor under componentwise errors is needed, or that the loss in part 1 is intrinsic. These results do not cover arbitrary topology or jointly inferring the graph prior.

## 2. Stokes shape derivative and a two-graph observation estimate

For a fixed unit vector f, let (u,p) solve −Δu+∇p=f, div u=0 with no slip. Along a graph interpolation domain deformation the Eulerian derivative satisfies homogeneous Stokes with boundary value −V_n ∂_n u. The differentiated forcing integral has no moving boundary contribution since u=0 at the boundary. Green's identity yields the usual Hadamard integrand |∂_n u|² V_n; the pressure term vanishes because ∂_n u·n=0 by incompressibility and the zero trace. The bottom weight is therefore −|∂_n u|² on the base torus and the top weight is +|∂_n u|², multiplying the respective vertical graph displacements, since the normal and arclength factors cancel. Solutions differentiate via smooth periodic domain pullback and coercivity of the divergence-free variational form. All bounds below are uniform on this interpolating path and in unit f.

The center recovery identity from the companion slit applies pointwise, unchanged in two horizontal dimensions. The observed complex C values have imaginary part ≤−1/(2π), so the change in center equals −(2π)⁻¹ times the imaginary part of ΔC multiplied by the integral of the reciprocal along the segment between the two C values. That coefficient is uniformly W^{1,∞}, using the graph priors. Thus interpolate the **graphs** and apply the shape derivative; each transport difference is a sum of pairings of ΔT and ΔC with weights of the same Sobolev regularity as |∂_n u|². The observed projected functions have uniformly bounded C² norms by their displayed formulas. Their unobserved high-mode L² tails are consequently O(N⁻²). If the weights are uniformly H^θ, their tail costs O(N^-θ). The measured portion costs O(ε) by Cauchy–Schwarz in the Euclidean error model. In the per-coefficient model its cost is governed by the low-frequency ℓ¹ norm of the weight, at most C N^{1−θ} for θ<1, and at most C√log(2+N) for θ=1, by summing (1+|n|²)^(-θ) over the two-dimensional square. This proves the stated reductions to boundary weight regularity and gives the matrix bound by taking the supremum over f.

Uniform global W^{2,p} Dirichlet velocity and W^{1,p} pressure estimates hold on these periodic C^{1,1} graph channels, for fixed finite p. These are the classical local Dirichlet Stokes estimates in C^{1,1} charts (for example [Galdi, Chapter IV](https://doi.org/10.1007/978-0-387-09620-9)), patched without vertical side boundaries by periodicity. The chart radii, cutoff derivatives, and constants are uniform at the fixed curvature and aperture bounds. A uniform energy and pressure normalization bound follows from the thickness Poincaré inequality and a divergence right-inverse obtained by Piola transport from a flat channel. Morrey embedding with p sufficiently large gives uniform C^{0,α} wall gradients for any α<1. Their squares are H^θ when θ<α, by the fractional Sobolev difference integral on a two-torus, proving part 1.

## 3. Small-slope H¹ boundary weights for the vector Stokes problem

We use the classical L² Stokes regularity estimate of [Fabes, Kenig and Verchota](https://doi.org/10.1215/S0012-7094-88-05734-1): for homogeneous Stokes in a bounded Lipschitz domain with connected boundary and flux-compatible W^{1,2} boundary velocity B, its boundary gradient and pressure up to constant have L² norm controlled by the boundary W^{1,2} norm. See also [Geng and Kilty](https://doi.org/10.1016/j.jde.2015.02.041). In applying it to a periodic homogeneous auxiliary flow V, cut the periodic cell at a pair of shifted vertical coordinate faces in each direction. Choose the shifts by Fubini so the L² integrals of |V|²+|∇V|² on the artificial cuts are bounded by a multiple of the volume integral. The resulting bounded cell has connected Lipschitz boundary with uniform chart constants (under, say, individual wall slopes ≤1). Data on the cuts are traces of the actual smooth periodic V, and all faces are flux compatible because div V=0. The trace H¹ norms on the cuts are thereby controlled without a boundary estimate on the physical walls. The pressure constant can be fixed with an additional volume L² norm for the actual gauge; the regularity pressure is L² in the bulk by its nontangential bound. Thus this use of the boundary estimate only adds a uniform bulk term. The base periodic W^{2,2}/W^{1,2} velocity/pressure estimates above supply the needed bulk bounds for V_i=∂_i u, p_i=∂_i p, i=1,2. These pairs solve homogeneous Stokes.

On either graph let b be its horizontal gradient and a=∂_z u on the wall (a three-component vector), and write D a for derivatives **along** the graph in base coordinates. Then the trace of V_i is B_i=−b_i a, and
```
D_i a = ∂_z V_i + b_i u_zz ,
(1+|b|²)u_zz = ∇p−f + (Δg)a + 2 b·D a ,
(u_zz)_3 = −Σ_(i=1,2) D_i a_i + Σ_(i=1,2) b_i (u_zz)_i .
```
Use h instead of g for the upper graph. The second identity follows by applying the two tangential derivatives to u=0; the third is the differentiated divergence equation.

Apply the second identity only to the horizontal components of u_zz, so its pressure terms are precisely the traces p_i controlled by Stokes regularity. Recover the vertical component by the third identity, without assuming a normal pressure-derivative estimate. Summing both walls yields, for |b|∞≤η, with harmless constants uniform for η≤1,
```
||D a||₂ ≤ C [||∇V||₂,wall + η(||p_i||₂,wall+1+M||a||₂+||D a||₂)] .
```
The above classical regularity estimate bounds the two trace quantities by C[1+Σ||B_i||_{H¹}], and ||B_i||_{H¹}≤C[(η+M)||a||₂+η||D a||₂]. Therefore the ||D a|| terms absorb when η≤η_* for a fixed positive η_* determined by the uniform constants. This argument uses body forcing and geometry prior in the bulk, not unknown boundary traction observations. Uniform L∞ of a follows already from the base W^{2,p} estimate; consequently |∂_n u|²=(1+|b|²)|a|² is uniformly in H¹. No individual higher wall derivatives are needed. This proves part 2 via Section 2.

## Verification and limits

Run `python3 check.py | cmp - replay.txt`. It checks elementary lattice bounds for the low-mode noise factor and the simple flat noise witness; PDE regularity and shape identities are mathematical arguments rather than a numerical solver. The exact lower witness keeps phase Fourier coefficients equal over the whole strip of low horizontal frequencies even for arbitrary vertical frequencies, but is not a counterexample to the two-band upper stability. The shape prior, complex registered measurements, known forcing/geometry normalization, and ideal no-slip Stokes applicability must all be justified separately in a physical experiment.
