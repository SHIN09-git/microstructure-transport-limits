# The same 500³ spectral twins also split in a kinetic transmission model

Author-side research stage. The [67%-solid 500³ logarithmic-power twins](../ct-log-spectrum-diffusion-holdout/README.md) also differ for genuine first-passage transport of a diffuse-wall Knudsen gas, and for its Poisson **isotropic linear scattering** extension at some finite mean free paths. Here the pore space is the brick union of its voxels, normalized specimen thickness one, outer solid boundaries reflecting, and z=0 and z=1 reservoir openings. The fractional diffusivity of a real PEM catalyst is not being inferred; the calculation is an ideal kinetic result for a synthetic pair. In particular it does **not** solve the specific pore-scale Kn≈1–3 regime identified in [Arai et al. §3.7](https://doi.org/10.1016/j.jpowsour.2026.239916). Their bulk-model validation remains separate. The collisionless model is the standard diffuse cosine-wall stochastic billiard; see [Comets et al.](https://arxiv.org/abs/1004.1206).

The conservative strict certified ratio A/B is >12 without bulk collisions; >7 at mean free path λ=2 sample thicknesses; >4 at λ=1; and >1.3 at λ=1/2. Kinetic throughput here is normalized by the incident flux density on an open reservoir, so these compare the same finite specimen and reservoir drive, not a rescaled dimensionless tortuosity.

## Kinetic event chain and reversible energy

Particles have speed one; flights terminate at a wall, reservoir, or at a bulk scattering event with independent exponential free path of mean λ (λ=infinity turns off the last mechanism). Wall departures obey the inward cosine law; bulk departure directions are isotropic. Reservoir openings absorb, and their injections use the same cosine law with common flux density. The embedded chain of event locations is reversible with intensity measure equal to area on boundary, and (4/λ) times volume on the interior. To check this in three dimensions, along a visible segment of length r the surface-to-surface forward kernel is exp(−r/λ) times cos_x cos_y/(pi r²), symmetric. The surface-to-volume kernel is exp(−r/λ) cos_x/(pi λ r²); the reverse volume-to-surface kernel is exp(−r/λ) cos_x/(4pi r²), producing the same product against intensity. The volume-to-volume kernel is symmetric. Visibility is mutual and tangent/corner cases are null. A collisionless flight uses the corresponding surface terms only.

The normalized transmission is the chain Dirichlet conductance between reservoir sets, with the energy `(1/2) integral nu(dx) K(x,dy) (q(x)−q(y))²` minimized under q=0 at the inlet, q=1 at the outlet. This follows from the first-passage harmonic function and detailed balance, or the usual reversible Dirichlet hitting-probability identity obtained by killing at the two reservoirs. The proof below only uses an electrode-electrode direct-flight term as a lower bound and an admissible trial energy as upper bound. Both are valid for that capacity even without estimating how many collisions actual paths make. The open continuous straight slit in B ensures positive transmission.

## Lower bound for A from no-collision trajectories

A contains a rectangular straight pore prism of width W=148/500 and transverse depth b=330/500 spanning the whole unit z length. At the inlet, the normalized cosine injection has slope density 1/[pi(1+u²+v²)²] in horizontal slopes u,v (solid angle Jacobian and normal cosine). For a slope (u,v), the area of starts that remain in that prism until the far end is (W−|u|)_+(b−|v|)_+. The probability of no bulk scattering is exp(−sqrt(1+u²+v²)/λ). Normalize the two positive triangular weights as probability laws: their masses are W² and b², and second moments are W²/6 and b²/6. The function (1+x)^-2 exp(−sqrt(1+x)/λ) has convex log and thus is convex on x≥0. Jensen gives the direct lower bound
```
G_A >= W² b² / [pi(1+c)²] * exp(−sqrt(1+c)/lambda),
c=(W²+b²)/6 .
```
Every such contribution goes straight between reservoirs without hitting even a wall in the favorable prism. No bounce-model approximation enters this lower bound.

## Upper bound for B from a narrow entrance sleeve

The first 72/500=ell layers in B form an exact full transverse rectangle of width w=2/500 and depth b, before it widens. Use q=min(z/ell,1). A pair with nonzero energy has at least one endpoint in the entrance sleeve or at the inlet. By reversibility the full half-energy is **at most** the integral with starting event restricted to these locations; pairs with both endpoints in the restricted set may be counted twice only in this upper estimate. Put a=w/ell=1/36. For a ray starting in the sleeve, either it hits an x-side sooner than its hypothetical crossing of width w, or it reaches z=ell or inlet first (at q saturation). The squared q change in any case, including an earlier bulk collision, is at most min(a² (v_z/v_x)²,1). No geometry assumption beyond the sleeve is made.

- On the two x-normal side faces, the cosine law makes v_z/v_x have density 1/[2(1+s²)^1.5]. Split its moment at 1 and 1/a to bound the expected clipped square by a²(log(1/a)+5/6).
- On y-normal side faces, the orientation in the tangential xz plane is uniform, so v_z/v_x is Cauchy. The clipped moment is at most 4a/pi by splitting the two integrals at 1/a. This likewise holds for isotropic bulk directions.
- At the inlet, v_x/v_z has density bounded by 1/2, so E[min(a²/(v_x/v_z)²,1)]≤2a by splitting at a.

Multiplying by the event intensity areas/volumes gives
```
G_B <= 2 b ell a²(log(1/a)+5/6)
       + 2 w ell (4a/pi) + wb(2a) + 16 b w²/(pi lambda).
```
The fourth term is the reversible bulk event intensity (4/λ) times sleeve volume with the bulk angular bound. This is an upper bound on the full boundary-plus-interior stochastic billiard conductance, not merely on a subset of trajectories.

## Exact replay

Run `python3 check.py | cmp - replay.txt` and `sha256sum -c SHA256SUMS`. Rational enclosures use pi between 3.1415 and 3.1416, log(36)<3.584, sqrt(1+c)<1.043, and (1−r/N)^N≤exp(−r) at positive r<N. For finite λ the certified lower increases and the upper decreases with λ, so any stated finite bound also holds for larger λ. These ratios are mathematical brackets on kinetic **transmission**, not full finite-tortuosity calculations, not a DSMC run, and not estimates for an experimental catalyst.
