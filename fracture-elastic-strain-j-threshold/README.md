# Elastic strain does not determine the conventional crack contour integral: a sharp Mode III threshold

Research draft, author checked; no independent review or experimental validation.

[Koko et al., Acta Materialia 121818](https://doi.org/10.1016/j.actamat.2025.121818) distinguish mapped elastic strain from the displacement gradients needed in quantitative fracture assessment. [Rice's classical contour argument](https://ntrl.ntis.gov/NTRL/dashboard/searchResults/titleDetail/AD653716.xhtml) concerns the elastic setting without independently prescribed eigenstrain, while [Lei–O'Dowd–Webster (2000)](https://doi.org/10.1023/A:1026574400858) already show why residual-stress problems can require a modified contour construction. Our narrower question is whether *identical full elastic strain* still pins down the usual elastic-energy/total-displacement contour expression, and at which admissible near-tip regularity the answer changes. No assessment is made of their model-based displacement recovery or of actual fracture energy in a solid with plastic dissipation.

## Setting and exact ambiguity

Use a homogeneous isotropic shear modulus μ>0 in a two-dimensional slit disk, polar angle θ∈(−π,π) with crack faces on the negative x-axis. In antiplane shear, let total scalar displacement u and eigen-shear vector p give elastic shear e=∇u−p, stress τ=μe, and elastic energy W=μ|e|²/2. Equilibrium is div τ=0, faces traction-free. Write the usual contour expression on a circular slit arc Γ_r:
```
J_u(r)= ∫_(Γ_r) [ W n_x - (τ·n) ∂_x u ] ds .
```
The subscript emphasizes total displacement. This is not stipulated to be the physical configurational force when p is present.

A direct Mode III solution is u₀=A sqrt(r) sin(θ/2), p₀=0, A≠0. Its circular traction is μ A sin(θ/2)/(2 sqrt r), the face traction vanishes, and J₀=μπ A²/4. Now choose a smooth radial cutoff χ=1 near r=0 and χ=0 near the exterior, and set
```
w=B χ(r) sqrt(r) sin θ,    u₁=u₀+w,    p₁=∇w .
```
Then e and τ are exactly unchanged. So are external displacements, crack-face displacements at all radii (sin θ=0 at both ±π), and displacement on the line directly ahead of the tip. The compatible perturbation changes no distributional curl of p even across the slit; away from the tip it is the gradient of the globally single-valued field Bχ(r)y/sqrt r. Its energy is stress-free in the eigenstrain formulation, and the antiplane shear perturbation is isochoric as a three-dimensional strain. The total strain and elastic strain fields are distinct objects in this construction.

Nevertheless, on every small circle in the plateau of χ,
```
J₁−J₀ = − μ A B/2 × ∫_(-π)^π sin(θ/2)
                     [ (1/2)cos θ sin θ − sin θ cos θ ] dθ
       = −2 μ A B/15 .
```
For the angular integral, integrating the general f(θ) in the bracket (f=sin θ) by parts gives a weight sin(3θ/2)−(1/2)sin(θ/2) paired with f; its integral is 8/5−4/3=4/15. Opposite or small perturbations B change the conventional contour value while retaining every elastic-strain sample and the specified displacement traces. Here ∇w=O(r^(-1/2)), belonging to volume L^p near the tip for all p<4, and to weak L⁴, but not strong L⁴ for B≠0. Thus specifying compatible displacement boundary data and the curl of eigenstrain does not remove the ambiguity at those regularities.

## Strong L⁴ is the sharp regularity threshold for the near-tip limit

Consider **any** two fields with equal elastic strain in the slit neighborhood, hence equal traction and energy, and let w be their total displacement difference with grad w in strong L^p near the tip. In particular equal e makes grad w their eigen-shear difference; no other trace identification is needed. Suppose the measured elastic stress obeys |τ|≤C r^(-1/2) near the tip. For p≥4,
```
(1/r) ∫_r^(2r) |J₁(s)−J₀(s)| ds
  ≤ C r^(1/2−2/p) ||grad w||_(L^p({r<|x|<2r}))  → 0.
```
Indeed Fubini turns the averaged absolute bound into (1/r) times the annular integral of |τ||grad w|, and Hölder contributes the annulus area factor r^(2−2/p). Circle traces here are a.e. radial restrictions, valid for the Sobolev gradient in polar Fubini; individual exceptional contours need not be meaningful. At p=4 the prefactor is constant but absolute continuity of the strong L⁴ integral still forces convergence. This proves stability in the averaged sense and, if the conventional contours independently have near-tip limits, equality of those limits. It does not assert their existence for arbitrary eigenstrain with only the stated integrability. For p<4 (even weak L⁴) the example above proves failure with an actual nonzero limit. More generally the same estimate with an elastic bound r^(-α) gives vanishing averaged shift for p≥2/(1−α), 0≤α<1, at the strong endpoint; sharpness outside the antiplane square-root field is not assumed.

On smooth annuli, the standard Eshelby-type vector W e_x−τ ∂_x u obeys
```
div(W e_x−τ ∂_x u) = −τ·∂_x p.
```
This follows by the product rule and equilibrium and explains why same elastic stress does not automatically grant the usual path-independent proof. One must specify how transformation work or plastic constitutive terms enter a **modified** physical force; those additional terms are not being inferred here. Face terms vanish for these circular comparisons because face traction and face x-normal contribution both vanish.

Run `python3 check.py | cmp - replay.txt` for the exact rational angular coefficient and integrability exponent. All results are for the stated classical antiplane model, sharp crack, and deterministic exact equivalence, not experimental loading or journal tier.
