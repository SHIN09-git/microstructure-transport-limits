# Near-homogeneous thermoelectric sign reversal has exponentially small optimal strength

Research note, author checked, not peer reviewed. Companion to the [finite-contrast sign examples](../same-sign-longitudinal-seebeck/README.md). This is a weak thermoelectric coupling theorem in a two-dimensional periodic linear model, not an efficiency estimate or a claim about a finite device. The weak-coupling expansion is taken at fixed thermal contrast and geometry, not uniformly in a joint limit.

Normalize the electrical conductivity identically to one and suppose the phase open-circuit thermal conductivity satisfies 1≤k(x)≤1+h. In the notation of the companion let the local Seebeck coefficient be τ s(x), 0≤s≤1. Define
```
D(k,s) = d/dτ at τ=0 of e_x^T S_eff(τ) e_x .
```
For sufficiently small h>0, the optimum negative part among periodic phases satisfies, with absolute positive constants,
```
exp(−C/h) ≤ sup_(k,s) max(−D(k,s),0) ≤ exp(−c/h).
```
The lower construction uses only two thermal values and three isotropic thermoelectric phases. In the iterated laminate limit it gives a truly longitudinal sign after a reflection step that removes x/y coupling. Strictly positive local slopes can be imposed, at the cost of making their common offset exponentially small in h. At exactly h=0 this first-order derivative is simply the spatial mean of s and cannot reverse. No lower bound at fixed noninfinitesimal τ as h→0 is asserted.

## 1. First variation and uniform upper bound

Let g=e_x+∇u solve the scalar thermal cell equation div(k g)=0 with mean g=e_x. At τ=0 the electric medium is homogeneous and its electric corrector is zero. Differentiate the energy for a combined unit x electric/thermal load and subtract the derivatives for the two pure loads. The result is twice the mixed derivative, so, since the effective electrical block at τ=0 is I and the mixed block there is zero,
```
D(k,s)=∫ s(x) g_x(x) dx .
```
For a direct justification, the energy coefficient perturbation is τ times the off-diagonal block s plus O(τ²) pointwise; the minimizing field changes by O(τ) in L², subtracting its two uniformly elliptic variational equations and testing against their difference. Expanding at the unperturbed minimizing field yields the stated derivative with an O(τ²) remainder uniformly over all phase geometries with 1≤k≤2 and 0≤s≤1. This uniform remainder also passes the derivative to successive homogenization limits: first compare fixed small nonzero τ difference quotients, for which the effective energies converge, then send τ to zero.

Write P for the periodic Helmholtz projection onto mean-zero gradients and k=1+b with 0≤b≤h. The cell equation gives
```
∇u = −P[b(e_x+∇u)].
```
On the unit torus ∥P∥_(L^p→L^p)≤C p for p≥2: its entries are classical second-order Riesz transforms, or use their periodic Calderón–Zygmund weak (1,1) and L² bounds, interpolation near one, and duality. Choose real p=c_0/h≥2 with c_0 sufficiently small so C p h≤1/8. The Neumann series constructs the solution in L^p and agrees with the energy solution by L² uniqueness on the unit torus. It gives ∥∇u∥_p≤1/7<1/4. In the set g_x<0 we have |∇u|>1, and (−g_x)_+≤|∇u|^p there. Thus every admissible s obeys
```
−D(k,s) ≤ ∫(−g_x)_+ ≤ 4^(−p).
```
The same proof is invariant under replacing e_x by any fixed unit vector. It bounds even unaligned periodic geometries at first order, because the electrical block at τ=0 is I. Adding a common slope b_0≥0 shifts the derivative by exactly b_0; positivity bounded appreciably away from zero relative to the permitted range of s thus prevents reversal at small thermal contrast.

## 2. Matching exponential scale via nested rotations

Let R=1+h≤2, set scalar host values κ_j alternating between 1 and R, and start at level 0 with a homogeneous target κ_0. A level j composite laminates a fraction w of the level j−1 composite with fraction 1−w of host κ_j I, in direction n_j. The single innermost target occurs with volume w^N, has s=1, and all the hosts have s=0; this requires only three phase types. For thermal work call the effective tensor of the j-level composite K_j. The variational arithmetic upper and harmonic lower matrix means imply
```
I≤K_j≤R I,   ∥K_j−κ_j I∥≤2 w h.
```
For the first inequality compare each local conductivity with 1 and R. For the second upper bound average directly; for the lower bound compare the mean inverse to κ_j^(-1)I+w(1−R^(-1))I, invert, and use R(R−1)≤2h.

For given parent gradient g, set v=n_j·g and t=g−v n_j, let a=n_j^T K_(j−1)n_j and b=n_j^T K_(j−1)t. The layer's common normal thermal flux is
```
J = (v+w b/a)/(w/a+(1−w)/κ_j),
g_in = t + ((J−b)/a)n_j .
```
This is the vector version of the normal flux continuity calculation in the companion. As w→0, for every fixed j the force-transfer map g↦g_in tends to
```
T_j^0 = I+(κ_j/κ_(j−1)−1)n_j n_j^T.
```
We need the stronger bound uniform in j. The preceding tensor estimate gives |b|≤2wh|g| and |a−κ_(j−1)|≤2wh. Since the denominator is ≥1/2, the flux formula gives |J−κ_j v|≤6wh|g| (use |κ_j−a|≤h, w≤1 and a≥1). Thus the exact transfer has operator distance at most 12wh from T_j^0. It has norm ≤1+2h if 12w≤1.

Choose the normals from outermost to innermost using the ideal maps. If κ_j/κ_(j−1)=R, tilt n_j by +π/4 relative to the current ideal gradient; if it is R^(-1), tilt by −π/4. In both cases the ideal force rotates counterclockwise by
```
φ=arctan((R−1)/(R+1)).
```
Take N=ceil((2π/3)/φ). After N steps the final ideal angle is between 2π/3 and 2π/3+π/4, so its x projection is at most −(1/2)R^(−N). The magnitude bound follows because the minimum singular value of any ideal map is ≥1/R. Also φ≥h/6, hence N≤14/h for h≤1. Therefore R^(−N)≥exp(−14). Telescoping the exact and ideal products gives a total force error at most 12wh N(1+2h)^(N−1)≤168 w exp(28). Take one fixed positive w so small that this is <exp(−14)/4 and 12w≤1. Then exact g_in at the innermost target still has x projection ≤−exp(−14)/4. Any required rational unit normals can approximate the finitely many ideal normals, preserving a strict margin by continuity. None of these constants is claimed optimal.

The mixed derivative for this precursor is precisely its target fraction times the target x projection by the first-variation formula (or by differentiating the hierarchical cell energy). Its magnitude is at least c w^N≥exp(−C/h) after adjusting constants. Reflect in y and laminate normal to x in equal parts as in the companion. The entire x block, hence its derivative and longitudinal reversal, is retained while the transverse coupling vanishes in the homogenized limit. At each h one can take scale-separated periodic approximants whose derivative is within any fixed fraction of the nonzero margin, as justified above by the uniform weak-coupling remainder and the iterated quadratic cell limits. A positive common local slope equal to a sufficiently small fraction of this margin preserves the negative derivative and makes every local slope strictly positive (one can uniformly rescale them into [0,1]). For each fixed h, small positive τ then gives an actual reversed linear transport coefficient at that fixed geometry. This is not a claim about a uniform τ budget, manufacturable level hierarchy, or sizeable observable inversion.

## Literature and replay

- The primary [Bergman–Levy thermoelectric composite theory](https://doi.org/10.1063/1.349830) covers the two-phase decoupling behind our companion. Local rotation through successive oblique laminations is also known in the *different* Hall observable; see [Kern and coauthors, Limits to the Hall Effect and Other Nonreciprocal Effects](https://doi.org/10.1002/adma.202517068), Section 5.3. The Hall sign mechanism involves other tensor weights; its contrast thresholds do not apply to this scalar mixed thermoelectric derivative. The present addition is the two-sided exponential scale for the specified weak coupling, not invention of successive rotation.
- For second-order Riesz background see [Bañuelos and Osękowski, Riesz transforms and related singular integrals on manifolds](https://www.math.purdue.edu/~banuelos/Papers/RieszManifolds.pdf); no sharp operator constant is needed.
- Run `python3 check.py | cmp - replay.txt`. The float replay checks the local-gradient transfer against the ideal rotated vectors at several finite ranks, using w=0.001 as a sampled numerical choice (different from the conservative proof constant), and reports only sign and rotation margins of the normalized force. The mathematical bound, not those floats or an underflowing tiny volume, certifies the nonzero global derivative.
