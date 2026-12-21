# Exactly three-point-matched spherical media with distinct bulk diffusion

Research stage, author-side proof. There are two dilute insulating-sphere packings with identical full oriented **three-point** phase laws at every real offset (therefore identical log power), but different periodic bulk x diffusivity. The spheres are pairwise disjoint and congruent, the pores connected, and the coefficient inside the spheres may instead be any fixed nonnegative contrast different from one. The example uses a rectangular periodic cell and an ordered thin-cell-then-dilute limit. This extends [the two-point sphere construction](../ct-spectral-twins-congruent-spheres/README.md) and uses the already public [binary exact-three-point voxel arrays](https://github.com/SHIN09-git/microstructure-transport-limits/blob/13e13ee78aab4a1ab40d94ec1a713ee94cf78c82/edge-transport/exact-three-point-pair.md) only for their discrete center positions. It is not a quantitative finite laboratory gap or a claimed result about a typical 67%-solid catalyst.

## 1. Exact three-point law after replacing occupied voxels by balls

The xy seeds in y-row increasing x order are
```
A0 = 1001, 0101, 0011, 0000;
B0 = 0111, 1000, 1000, 1000.
```
Use the seed on z grid indices 0,1 and its complement on z indices 2,3. Both 4³ arrays have 32 occupied locations and signed phase anti-periodicity at z shift two. Their xy seed pair counts are the same at every integer displacement (6 at zero and 2 elsewhere); together these facts prove all third-order oriented correlations match on the grid: the pair functions factor by the axial sign, and odd signed moments vanish. Place radius-epsilon balls at the occupied positions on the rectangular torus of periods (4d,1,1), with x coordinates d times x indices and the other coordinates grid index divided by four. For epsilon<min(d,1/4)/4 the balls are disjoint. Products of up to three solid indicators expand into sums of products of translated ball kernels. Each tuple integral depends just on its ordered relative center displacements; the exact finite correlation counts therefore give equality on the continuum torus for every real sample displacement. Complementary pore and arbitrary binary word probabilities follow by algebra. If desired repeat the thin x period to fill a cubic cell when 1/(4d) is an integer; periodic energy minimizer averaging leaves the response unchanged.

## 2. A general cancellation rule for separated small spheres

In a translation-invariant host with uniform load, let T_ij be the regular or off-center periodic Green Hessian as in the [six-sphere single-layer calculation](../ct-spectral-twins-congruent-spheres/README.md). For k-deck-matched center arrays, all contributions using at most k−1 sphere-to-sphere reflections cancel **exactly before taking the radius limit**. Indeed the layer density expansion is the convergent series sum_j (D C)^j Dg on scaled spheres; D is the identical isolated sphere inverse, g the identical load, and C_ij depends only on signed relative center position including uniform self regular block. Each term with j reflections sums a product of j such operators along an ordered path with j+1 vertices, paired against the identical incident test weight. That complete path displacement tuple is among the (j+1)-deck counts. Coincident indices are allowed. Thus higher spherical harmonics in these canceled terms do not create an earlier difference.

On fixed centers C=O(epsilon³), and its leading scaled operator acts on the dipole with Green Hessian as proved previously. Put c=4pi(1−kappa)/(2+kappa), with kappa fixed inclusion coefficient relative to host. For the three-deck pair the first surviving term, at three reflections, is
```
K_A,xx−K_B,xx =
 (c^4 epsilon^12 / V) [ e_vec^T T_A³ e_vec − e_vec^T T_B³ e_vec ]
 + O_d(epsilon^13),
```
where V=4d is volume and e_vec is e_x repeated at every center. The sign comes from summing E=e−c epsilon³ T E and the mean flux e−c epsilon³ sum E/V. One higher reflection is at least order epsilon³ smaller in the density, and replacement of each regular off-center operator by its leading dipole contributes an extra epsilon. The thin cell is taken fixed in this radius expansion.

## 3. Make the third-reflection difference nonzero by a thin x period

The short x circle has length 4d. At same-transverse-row points, the leading axial Hessian comes from the free-space image chain along this short period. For displacement of one grid step, its normalized sum of |j+4n|^-3 is a=7 zeta(3)/8; for two grid steps it is b=7 zeta(3)/32=a/4. The common regular self axial contribution of nonzero x images is q=2 zeta(3)/4³. All are multiplied in T_xx by 1/(2pi d³). Off-row coupling and the remainder at same-row locations are O(d^-1) relative to this d^-3 leading description, in all Hessian components. A direct justification separates x modes. The x-zero Fourier mode is the transverse two-dimensional torus logarithmic Green function divided by 4d, with regular Hessian correction O(d^-1). The nonzero x modes on the transverse plane have heat-kernel representation with mass 2pi|k|/(4d),
```
G_mass(r)=integral_0^infinity exp(−mass² t−r²/(4t)) dt/(4pi t).
```
Transverse torus modes are its periodization, and images separated by fixed transverse margins decay exponentially (differentiate under the integral and split the exponent using mass²t+r²/(4t)≥mass*r). For same-row values, subtract the Green function on the infinite transverse cylinder, whose x-periodic free-image chain has the stated Hessians after grouping n and −n (the derivative series itself converges in x). The only zero-mode difference is the smooth torus–plane logarithmic correction. Off-row nonzero modes are exponentially small, and the transverse zero-mode Hessian is O(d^-1). On each same-row leading block reflections in the two transverse coordinates make e_x invariant, so only the axial scalar weights matter in the cubic contraction.

After taking out a and the physical factor, the diagonal q/a is the same in both arrays and the off-diagonal row matrix M has entries 1 for odd x displacement and 1/4 for x displacement two, zero on the diagonal. With e repeated equally across occupied centers the exact checker gives
```
path order:         0      1      2      3
A contraction:    32     36     57    429/4
B contraction:    32     36     57    345/4
```
Thus adding the self scalar diagonal leaves the cubic difference exactly 21. For d sufficiently small, the actual Hessian cubic difference is positive (leading (a/(2pi d³))³·21 and error O(d^-7)). Select this d, then let epsilon be sufficiently small at fixed d. The resulting x diffusivity of A is strictly larger, regardless of the sign of c since c^4>0. This proves a strict physical-property separation without relying on the voxel-phase connectivity mechanisms of the precursor array.

Run `python3 check.py | cmp - replay.txt` and `sha256sum -c SHA256SUMS`. The checker enumerates integer three-deck counts and exact rational short-period path sums; it does not numerically solve a thin-cell PDE.
