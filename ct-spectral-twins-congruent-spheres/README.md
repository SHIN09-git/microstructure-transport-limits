# Even nonoverlapping congruent spherical obstacles can be spectral twins with different diffusivity

Research stage, author-side analytic check. The preceding [catalyst-inspired 500³ obstruction](../ct-log-spectrum-diffusion-holdout/README.md) used strongly layered synthetic shapes. Here two media each consisting of six congruent **disjoint spherical solid inclusions** have identical volume, exact full continuum two-point function, and exact full Fourier power, but strictly different periodic bulk diffusivity in one direction. A fixed finite inclusion/matrix contrast distinct from one also works, including zero inclusion diffusivity. The example is dilute, so it does not establish a gap within the authors' dense 67%-solid sphere generator or at a specified voxel radius. Its point is that using spherical building blocks alone does not make log-power features injective for transport.

The centers are scaled copies of [Bloom's classical homometric six-point sets](https://doi.org/10.1016/0097-3165(77)90013-9). The interaction calculation uses the periodic Green function and reflection of spherical harmonics. [Jeffrey's pair expansion](https://doi.org/10.1098/rspa.1973.0130) and [McPhedran–McKenzie periodic sphere computations](https://doi.org/10.1098/rspa.1983.0036) are prior context; the new statement here is the homometric comparison for a nonzero third-order term, not priority on the expansion method.

## 1. Equal features and the exact different center statistic

Use the unit cubic torus, with six centers on its x axis, x_i=x_0+d s_i, in an unwrapped interior cluster (d>0 sufficiently small), where
```
A={0,1,4,10,12,17},  B={0,1,8,11,13,17}.
```
Their signed ordered difference multisets, including the diagonal, agree. Radius epsilon is the same in both media, with epsilon<d/4 so balls are disjoint. The indicator transform factors into the ball form factor times the center sum, and the squared center magnitude is the transform of the ordered difference multiset. This yields identical full continuum powers, DC and covariograms, even after using the complementary pore indicator. Yet the following triple-sensitive statistic differs:
```
sum_j (sum_{i!=j} |s_i−s_j|^-3)^2 |_A
− sum_j (sum_{i!=j} |s_i−s_j|^-3)^2 |_B
= 614050367258482703 / 7153229866438656000 > 0 .
```
The statistic sums squares of *row* interaction totals, so their common pair-distance histogram does not fix it.

## 2. Uniform-radius spherical inclusion expansion at fixed centers

Let the matrix scalar coefficient be 1 and inclusion coefficient kappa≥0, kappa≠1, fixed. Write c=4pi(1−kappa)/(2+kappa). For kappa=0 impose insulating exterior Neumann walls; an auxiliary harmonic interior may still be used in a continuous layer representation. For a uniform applied direction e, let G be the unit-torus Green function solving −Delta G=delta_0−1, and write G=G0+R near 0 with G0=1/(4pi r). Set T_ji=D²G(x_j−x_i) for i≠j and T_jj=D²R(0). All derivatives are evaluated at fixed center separation while epsilon→0. The expansion is
```
e·K e = |e|² - c epsilon³ N|e|²
          + c² epsilon⁶ sum_{ji} e·T_ji e
          - c³ epsilon⁹ sum_j |sum_i T_ji e|²
          + O(epsilon^11),
```
with N=6 here. The error constant may depend on the fixed d, not uniformly as the centers coalesce.

For details represent the periodic correction as a sum of periodic single layers on the ball boundaries with zero-mean surface densities. On a radius-epsilon sphere the free single layer's exterior radial derivative multiplies harmonics of degree l by −(l+1)/(2l+1) and the interior derivative by l/(2l+1). The transmission condition gives isolated block inversion
```
mu_l = (1−kappa)(2l+1)/(l+1+kappa*l) * (partial_n H)_l
```
for the incident harmonic H at that sphere; it also gives the insulating formula when kappa=0. The inverse blocks are uniformly bounded on the zero-mean unit-sphere L² densities. Every off-center or self-regular differentiated layer has operator norm O(epsilon³): area gives epsilon² and zero density mean allows subtracting the constant-in-source Taylor term, gaining epsilon. Regular layers are harmonic near each target center since the Green constant Laplacian disappears against zero mean. The isolated inversion plus these small interactions is a convergent Neumann argument, proving bounded densities and the existence of the representation. Uniqueness gives the usual periodic corrector.

Let E_j be incident gradient at center j. Its incident normal l=1 coefficient is exactly E_j·omega by harmonicity, hence moment M_j=integral (y−x_j) mu_j(y) dS_y equals c epsilon³ E_j. The non-l=1 density components are O(epsilon⁴) in the scaled L² norm: the incoming regular-field Hessian is O(epsilon³), and its normal derivative differs from the linear harmonic coefficient by O(epsilon⁴) on the sphere. Degree zero is exactly absent by harmonicity and zero-mean inversion. A pure l=1 density produces exactly the periodic dipole −M_j·grad G away from its sphere, by the spherical mean-value identity applied to grad G (or orthogonality and Taylor; Delta G is constant off the pole). The regular self part obeys the same identity with R. The residual higher modes have neither monopole nor dipole; a second source Taylor estimate then bounds their differentiated remote field by epsilon^4 times O(epsilon⁴), i.e. O(epsilon⁸). Therefore
```
E = e - c epsilon³ T E + O(epsilon⁸)
  = e - c epsilon³ T e + c² epsilon⁶ T² e + O(epsilon⁸),
```
where e repeated at all centers is used in the block-vector expression.

The interior first harmonic gradient on each sphere is (3E_j/(2+kappa)), and all higher interior harmonics have zero volume-mean gradient. Averaging the flux over the whole cell gives the exact relation K e=e−c epsilon³ sum_j E_j, also by integrating the exterior Neumann flux for kappa=0. Substitution yields the displayed expansion. The order-epsilon^9 term uses block symmetry T_ji=T_ij^T; no epsilon^8 quadratic multipole energy term has been silently discarded, because first-harmonic extraction is exact and higher densities feed back into the incident center gradients only at order epsilon^8.

## 3. The third-order term separates the pair

Take e=e_x. The order-epsilon⁶ pair term agrees identically for A,B because the full signed differences match, including the same diagonal regular Hessian. For small fixed d, the x-column of D²G(d k e_x) is (2pi d³ |k|³)^-1 e_x+O(1) since the torus regular part is smooth near zero (other components do not affect this leading expression). The difference of the order-epsilon⁹ row-square sums is therefore the stated positive rational number times (2pi)^-2 d^-6 plus O(d^-3). First choose d sufficiently small to fix this sign, then epsilon sufficiently small with d fixed. For kappa<1, A has strictly **smaller** x diffusivity than B; the sign reverses for kappa>1. This is an exact existence result, not a practical large effect. Homometry holds at every allowed radius and offset; the perturbative transport proof selects small radii but does not assume statistical averaging.

Run `python3 check.py | cmp - replay.txt` and `sha256sum -c SHA256SUMS`. The replay verifies the integer signed differences, the exact rational third-order separator, and the dipole/mean-flux coefficient for example fixed contrasts; the periodic PDE estimate is analytic above.
