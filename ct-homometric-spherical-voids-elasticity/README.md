# Homometric congruent spherical voids can be strictly softer in every elastic load

Research stage, author-side proof. The [two homometric six-sphere geometries](../ct-spectral-twins-congruent-spheres/README.md), when interpreted as six congruent traction-free spherical cavities in a periodic isotropic linear elastic solid, have identical exact full phase Fourier power and all two-point functions yet **strictly ordered effective stiffness tensors in the Loewner sense**: one is softer for every nonzero symmetric strain. The first difference has order epsilon^9 for fixed center separation and sufficiently small void radius epsilon. This is a dilute periodic linear-elastostatic statement, not a finite specimen failure prediction, an experiment, or a claim that the actual magnitude is large. It is distinct from the [hidden-load inertia calculation for corrugated interfaces](../ct-elastic-hidden-load-spectrum/README.md).

Classical context: [Ammari–Kang–Lee on elastic moment tensors](https://www.global-sci.com/JCM/article/view/11804) and [Parnell's Kelvin/Eshelby conventions](https://doi.org/10.1007/s10659-016-9573-6). The nontrivial part here is the explicit homometric cancellation followed by a nonzero sign **uniform in all six elastic loads**, not priority on elastic polarization or layer potentials.

## 1. Elastic reflection and the positive spherical polarization

Let C be the isotropic matrix elasticity tensor, mu>0 and 3lambda+2mu>0, and E a symmetric imposed affine strain. Work on the periodic solid outside spherical traction-free cavities, with periodic displacement correction and unit cell volume. Extend the solution inside each void by solving the homogeneous elastic Dirichlet problem with the same boundary trace; its modulus there is merely for the extension, not counted in physical energy. Periodic Kelvin single layers represent the resulting traction jumps mu_j. The jump is interior traction minus exterior traction on the outward normal of the ball; in a cavity exterior total traction vanishes. Each degree-zero vector integral is zero and each first moment M_j=integral mu_j(y)⊗(y−x_j) dS is symmetric, by inside force and torque balance (symmetric stress).

For one unit spherical cavity in free space, with incident affine strain E, define P E as its symmetric jump moment. Rotation covariance is inherited from the isotropic geometry. Positivity and symmetry have a direct energy proof. If v_E is the decaying exterior reflection field, then
```
E : P F = |B_1| E:C F + integral_exterior eps(v_E):C eps(v_F).
```
Indeed integrate the interior traction moment against E x, and integrate the C E normal traction against the extension's boundary reflection trace; the corresponding exterior boundary traction of v_E, on the pore-domain exterior normal, is C E n with n the sphere outward normal. The exterior Green identity gives the displayed mutual work. Hence P is symmetric positive definite on symmetric strains. For a radius-epsilon sphere the affine moment is epsilon³ P E by rescaling.

For smooth harmonic incident displacement near a sphere, the isolated exterior traction-free reflection to its scaled layer density is a bounded linear map in standard energy/trace spaces. One may use the exterior Neumann variational problem (Korn coercivity in the decaying energy space) and harmonic Dirichlet extension inside; continuity of displacement and balanced traction jumps give the single-layer representation. This avoids assuming a scalar spherical harmonic diagonalization for the Lamé traction operator. After rescaling, the known off-center or regular-self gradient operator on the balanced layer density is O(epsilon³) at fixed site separation: area contributes epsilon² and subtracting the source constant using zero net force contributes epsilon. The smooth cutoff Kelvin remainder is used for the regular self term. Thus all reflections converge in an operator Neumann series for small epsilon, with error controlled at the fixed center configuration. For an affine incoming field, incident rigid motion causes no traction and hence no moment; at leading order the response is exactly P applied to its strain. The leading transfer between two moment tensors is the symmetric-gradient Kelvin Hessian as below; Taylor changes from the higher moments and the target variation bring an extra epsilon.

## 2. Pair terms cancel exactly and the third interaction is a positive square

The mean stress of the physical solid is exactly (C E-sum_j M_j): integrate stress in the periodic full cell using the compatible extension, then subtract the cavity stresses, whose volume integrals equal their jump moments by integration by parts. Therefore the energy correction for an affine load is the negative pairing of E with these moments. With the notation T_ji for the symmetrized target/source Hessian (sign chosen so the incident strain is reduced by T times the source moment), T obeys block reciprocity by Kelvin symmetry. The leading second-reflection contribution to the scalar (E:C_{m eff}E) is
```
−epsilon^9 sum_j [ sum_i T_ji (P E) ] : P [ sum_i T_ji (P E) ] .
```
Indeed the screened moment expansion begins epsilon³ P E−epsilon⁶ P T P E+epsilon⁹ P T P T P E; target functional is −E paired with the total moment. Reciprocity converts the last term to the displayed square. The error beyond this leading second-reflection contribution is O(epsilon^10)|E|² at fixed centers (additional reflections have another epsilon³). Lower harmonics in the isolated elastic scatter need not be assumed pure dipoles: the zero-reflection term is identical for the two samples, and the **entire one-reflection term** cancels exactly because its kernel, including all surface harmonic orders and the regular self block, depends only on the ordered pair displacement. The two center arrays have exactly equal signed pair differences.

For collinear centers with scale d≪1 and load arbitrary E, write B for the normalized free-space axial transfer on symmetric matrices (one common constant and d^-3 are factored out). The free Kelvin Hessian at between-center displacement d s e_x is (d^-3 |s|^-3) times a single fixed tensor with this B, plus O(1) from the periodic regular part. The difference of the row-square expressions above is therefore the positive exact Bloom row-square separator
```
614050367258482703 / 7153229866438656000
```
times the common d^-6 constant and the quadratic form (B P E):P(B P E), plus O(d^-3)|E|². The rational constant was checked in the linked scalar sphere study. To conclude uniform sign, it remains to show B is invertible, not merely nonzero on a chosen compression.

## 3. The axial Kelvin strain transfer is nonsingular

Put tau=3−4 nu, where a stable compressible isotropic solid has −1<nu<1/2, hence 1<tau<7. Normalize away the positive Kelvin prefactor. In ordinary symmetric coordinates (xx,yy,zz,yz,xz,xy), direct second differentiation of `tau delta_ij/r + x_i x_j/r³`, followed by symmetrizing the target strain and contracting a symmetric source, gives
```
B =
 [[2tau+2, -2, -2, 0, 0, 0],
  [-2, 2-tau, 1, 0, 0, 0],
  [-2, 1, 2-tau, 0, 0, 0],
  [0,0,0,1-tau,0,0],
  [0,0,0,0,(tau-7)/2,0],
  [0,0,0,0,0,(tau-7)/2]].
```
An opposite sign convention for T does not change the quadratic form. The yy−zz eigenvalue is 1−tau, and the two-dimensional normal subblock (xx, equal yy/zz) has determinant −2(tau−1)². The shear factors are nonzero in the stable range. Thus B and P are both invertible and (B P E):P(B P E)>0 for every E≠0, with a uniform positive minimum on the six-dimensional unit sphere of strains at any fixed matrix constants. First choose d small to dominate the periodic O(d^-3) correction, then epsilon small at that fixed d to dominate the radius remainder. The sign in Section 2 gives (C_{m eff,B}-C_{m eff,A}) strictly positive definite. This is an ordering, not an isotropy claim; both packed samples may be anisotropic.

Run `python3 check.py | cmp - replay.txt` and `sha256sum -c SHA256SUMS`. The checker differentiates the normalized Kelvin expression at the axis by exact tensor formulas and checks the determinants, as distinct from the analytic periodic argument.
