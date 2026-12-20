# What extra observation is needed when a prospective crack extension can close?

Author-checked theory draft; not independently reviewed or experimentally validated.

The [frozen-eigenstrain relaxation result](https://github.com/SHIN09-git/microstructure-transport-limits/tree/7b5e5cecd82928ed642824881e3ef38c904bf67b/fracture-frozen-eigenstrain-release) shows that current stress determines bulk release for a prescribed traction-free advance in linear elasticity. Work on [initially closed cracks](https://www.sciencedirect.com/science/article/pii/S0020768398003345) instead permits unilateral frictionless contact. Here a variational formulation distinguishes current stress from the additional state needed when closure is permitted. We give a small verified example in a reduced elastic model, not a kinking asymptotic or material prediction.

## The additional datum is gap, not full total displacement

Keep known geometry, elasticity, loading, and fixed spatial eigenstrain. In the advanced crack domain let V be the homogeneous increment Hilbert space with elastic inner product a. Let Qv be the normal displacement jump on the candidate frictionless contact set; tangential jump is unconstrained. Let g≥0 be the current reference normal gap on those faces, including zero gap on the newly released material interface when simple noninterpenetration is used. For linearized fixed contact geometry the admissible increments are the closed convex set K(g)={v∈V: Qv+g≥0}. Assume trace constraints and residual are well-defined (or use the coercive quotient). Let x be the elastic Riesz representative of the current residual. The same quadratic expansion as in the traction-free case gives:

    D(g,x) = sup over v∈K(g) of [a(x,v)−a(v,v)/2]
           = [||x||_a²−dist_a(x,K(g))²]/2.

Thus current stress and gap g suffice. The current full displacement field or old eigenstrain construction is not additionally required. Current stress can include contact reactions; these enter the residual before optimizing over the new feasible set. Friction, adhesion, changing normal direction and surface separation work would change this model. Zero-volume extension and fixed bulk moduli are essential.

If the traction-free optimum x already belongs to K(g), then D=||x||²_a/2 as before. If it violates the inequality, D is strictly less by the squared distance term. Unmeasured gap then matters if changing it makes x feasible or closer. For example, in a two-mode reduced system write v₁ as old-face opening increment and v₂ as new-face opening. Take a(v,v)=v₁²+2ρv₁v₂+v₂² with 0<ρ<1, residual ℓ(v)=v₂, and K(g)={v₁≥−g,v₂≥0}. The unconstrained optimizer is x=(−ρ,1)/(1−ρ²). For g=0, optimizing gives v₁=0,v₂=1 and D=1/2. For g≥ρ/(1−ρ²), D=1/[2(1−ρ²)]. The residual and elastic quantities are unchanged though the drop differs. This is a finite-dimensional example, not a real crack solution. In a continuum problem the same logic applies whenever one feasible gap excludes the optimal traction-free increment but a larger realizable gap admits it. A compatible displacement/eigenstrain change on an already cut geometry can shift the reference gap while preserving stress; this proof does not claim every continuum specimen admits the example's pair.

## Error bounds and bracketing

If g_-≤g≤g_+, nested feasible sets give D(g_-,x)≤D(g,x)≤D(g_+,x). Thus one calibrated lower and upper gap estimate provide an energy bracket.

With fixed g there remains the square-root stress stability of the traction-free model:

    |sqrt(2D(g,x₁))−sqrt(2D(g,x₂))| ≤ ||x₁−x₂||_a.

The optimizer is v=P_K x, and the differentiable value D has gradient v (differentiate squared distance to the closed convex set). Since 0∈K, the projection inequality gives a(x−v,v)≥0, whence D≥||v||²_a/2. The gradient of sqrt(2D+ζ) has norm ≤1 for ζ>0; send ζ to zero. The old stress energy norm controls ||x₁−x₂||_a by the same dual Cauchy–Schwarz inequality as before, with fixed external loads. For zero gap, K is a cone and sqrt(2D)=||P_K x||_a; the equality need not hold with a nonzero reference gap.

Suppose |g₁−g₂|≤δ q pointwise and q has a finite-energy opening lift: one homogeneous displacement w⁺∈V satisfies Qw⁺≥q≥0 on the constrained faces. Every v feasible for g₁ maps to v+δw⁺ feasible for g₂, and conversely using the same addition. Distances to the two sets from x differ by at most δ||w⁺||_a. Since 0 belongs to both sets, their distances are at most ||x||_a, giving |D(g₁,x)−D(g₂,x)|≤||x||_a δ||w⁺||_a. The gap bound is a weighted, liftable geometry-error estimate; a constant pointwise envelope extending to a bonded tip need not permit such a displacement. This distinguishes stress error from gap error without assuming an instrument tolerance.

Run `python3 check.py | cmp - replay.txt` for exact two-mode arithmetic. No constitutive crack-growth law, kinking criterion, or actual contact simulation is provided.
