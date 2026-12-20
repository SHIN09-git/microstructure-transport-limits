# Exact energy crossover for a sinusoidally corrugated membrane pair

Research note, author checked, not peer reviewed. We refine the [shallow-corrugation order law](../corrugated-membrane-release-crossover/README.md) to its exact coefficient in a simple elastic model. Take the unit three-torus, bulk quadratic density Q(e)=|e|² (fixed homogeneous positive linear elasticity in both phases), two interfaces z=ε F(x) and z=1/2+ε F(x) mod one, F(x)=cos(2πx), and imposed E=e_x⊗e_x. The surface term is λ times the squared tangential membrane strain with the same trace convention as before. Nothing here imposes bending energy, residual stress, finite-strain stability, or hardware imperfections.

Let k=2π, t=k/4, and define
```
D = 4k sinh(t)^2 / [3 sinh(t) cosh(t)+t],
G_* = k^4/(2D).
```
If ε↓0 and λ ε²→β∈(0,∞), then
```
ε² W_(ε,λ)(E) → 2β/(1+β G_*).
```
If λ ε²→∞ the same scaled energy tends to 2/G_* (the perfectly released coefficient at this scaling). If λ→∞ but λ ε²→0, the unscaled comparison W/λ→2 holds. These are joint asymptotics for the given geometry, with amplitude-small strain elasticity, not a calibration of an empirical coating.

## 1. Effective trace minimization at the crossover

By convexity and translation invariance in y, average all correctors in y without increasing energy; their y component can then be removed because its bulk and tangential contributions are nonnegative uncoupled squares. Put U=ε w=(X,0,Z), normalized to zero ambient mean. Let z_j∈{0,1/2}. For β finite positive, the limiting minimization is
```
inf_U { ∫_T² |e(U)|² dx dz + β Σ_(j=0,1) [1−L_j(U)]² },
L_j(U)=∫_0^1 F''(x) Z(x,z_j) dx,
```
over periodic H¹ U with each X(x,z_j) **constant in x**. For β=∞ replace the penalty by the exact conditions L_j(U)=1. The membrane dependence is an averaged scalar, but the horizontal trace constraint is essential and is derived rather than assumed.

For the lower, bounded scaled energy bounds U in H¹ by Korn. If η_j is the x-direction axial membrane strain on the actual graph and X_j^ε,Z_j^ε its U traces, the exact tangential identity is
```
(1+ε² F'^2) η_j = 1 + ε^(-1) ∂_x X_j^ε + F' ∂_x Z_j^ε.
```
The actual graph traces converge in L² along a weak H¹ subsequence to the flat traces: squared L² difference from the trace at z_j is bounded by Cε∫|∂_z U|² by vertical integration, and flat traces are compact into L². In the identity multiplied by ε, the η part tends to zero in L² and the Z derivative term tends to zero distributionally; hence the limiting X trace is constant. Integrating the exact identity over x removes ∂_x X, and the last term is −∫F'' Z_j^ε→−L_j(U). Weighted Cauchy–Schwarz bounds the j-th scaled membrane energy below by
```
(λ ε²) [1−∫F'' Z_j^ε]² / ∫(1+ε² F'^2)^(3/2),
```
giving the penalty or the limiting constraint. The bulk lower follows from weak lower semicontinuity and ε E→0.

For the upper take a smooth admissible U and first shift vertically by z↦z−εF(x) to align its traces exactly on both corrugated sheets. Add ε times a horizontal correction near each sheet, with a smooth cutoff in the shifted z coordinate and with trace H_j(x) chosen by
```
H_j' = (1−L_j(U)) −1−F' ∂_x Z(x,z_j).
```
The right-hand side has mean zero; the resulting exact axial numerator is the constant 1−L_j(U). Thus the membrane energy converges to the displayed penalty, or vanishes identically if β=∞ and L_j(U)=1. The bulk field converges strongly in H¹. Smooth trial density under the X-trace constraint follows by subtracting a smooth z-only function interpolating the two trace constants and approximating the remaining zero-trace functions inside the two strips; Z has ordinary periodic smooth approximation. For β=∞ correct the two L_j by fixed smooth vertical fields localized near each sheet with nonzero L_j there and no trace on the other sheet. These finite corrections vanish along the approximation and leave the X constraint intact. This establishes equality of limiting infima (with a priori bounded sequences supplied by the recovery trials).

## 2. Solve the exact reduced minimum

Since the objective and constraints are convex and invariant under z↦z+1/2, average to impose half-period symmetry. This gives L_0=L_1=l. Since F'' contains only the first horizontal cosine, Fourier-orthogonality of the constant bulk quadratic energy and linear trace conditions allows us to retain only that Fourier pair; all other modes can only add energy. Within the pair the two real blocks decouple. Only the block
```
X(x,z)=A(z) sin(kx),      Z(x,z)=B(z) cos(kx)
```
is forced, with A(0)=A(1/2)=0 and B(0)=B(1/2)=v=−2l/k². The other block has homogeneous data and is optimally zero. In a half-period strip the bulk quadratic after integrating x is
```
∫ [ (k² A²+B'^2)/2 + (A'−k B)^2/4 ] dz.
```
Its Euler equations are `−A''+2k²A+kB'=0` and `−2B''+k²B−kA'=0`. Center the strip with ξ=z−1/4, d=1/4, t=kd. By reflection symmetry B is even, A odd, and one checks that the following solve both equations and the four end data:
```
B(ξ)=a_1 cosh(kξ)+b_1 ξ sinh(kξ),
A(ξ)=(−a_1−3 b_1/k) sinh(kξ)−b_1 ξ cosh(kξ),
a_1=−b_1(3/k+d coth(t)),
b_1=−v/[3 cosh(t)/k+d/sinh(t)].
```
In particular B'(d)=−2 b_1 sinh(t). By integration by parts the strip quadratic energy is the half boundary pairing of displacements and their variational fluxes, equal here to v B'(d) because A endpoints vanish and B' is odd. The two equal strips therefore cost `D v²=4D l²/k^4` in total, with D as stated. Minimizing `4D l²/k^4+2β(1−l)²` proves the crossover. Under β=∞ take l=1 and obtain 4D/k^4=2/G_*.

Finally for λ ε²→0 and λ→∞ the affine trial gives W≤2λ(1+O(ε²))+O(1). For a minimizing sequence in the actual W, the unscaled bulk/trace estimate gives `|∫F'' Z_j^ε|≤C ε sqrt(λ+1)=o(1)`. The axial lower above without scaling then gives W≥2λ(1−o(1)). This verifies the flat-side asymptotic without interchanging the λ and ε limits.

## Replay

With Python 3 and SymPy, run `python3 check.py | cmp - replay.txt`. The replay checks the exact trace correction identity and the Euler-mode and scalar minimization algebra (hyperbolic identities encoded symbolically). The limiting variational argument is analytic, not a finite-element fit or a laboratory coating prediction.
