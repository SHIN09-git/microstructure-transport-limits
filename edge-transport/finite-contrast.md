# Finite contrast certificates for the balanced cubic pair

Research draft, not peer reviewed. This supplement replaces none of the asymptotic arguments. It gives strict variational bounds at fixed contrasts for the [balanced pair](balanced.md), and for a finite *family* with independently adjustable core radii and axial intervals. The source base is [c21ffc5f](https://github.com/SHIN09-git/microstructure-transport-limits/tree/c21ffc5f117ebeb7e334b86139736f94b5d5d208), with the [rounding law](rounding.md) at [b7bf833e](https://github.com/SHIN09-git/microstructure-transport-limits/tree/b7bf833e38a60618793587c6eadbed0be1d320f2).

Everything below is in the continuum model with voxel width one, $c=1/\eta$, and direction $e_x$. The proof uses a scalar upper trial for B and **true two-dimensional slice fluxes** to lower-bound A. It neither uses nor implies a 3D reciprocal law.

### Two test regimes

- **Vanishing-budget nominal:** $\lambda=\eta,\ h=\eta^2$ at each contrast. These are the fixed-contrast instances of the same parameter rule as the asymptotic theorem. They have exact two-point agreement and cubic symmetry. At the highest contrast the subvoxel features in this regime are extremely small.
- **Fixed-geometry tolerance:** At every alternating lattice edge, independently choose $\lambda_j\in[1/125,1/80]$ and $h_j\in[1/50000,1/10000]$. Define B by the central-high reversal in an otherwise low core, and compensate the **total** deficit by equal face-centre hemispheres. Let A be the complement, shifted one cube, of any cell made by that B rule. A and the compared B need not use the same choices. This class does not depend on contrast. If every edge uses the same pair of parameters, the tensors are scalar. Otherwise the bounds are directional. Exact two-point agreement holds for complementary/translated counterparts, not for otherwise independent shapes.

The second regime keeps both phase fractions exactly $1/2$, and keeps the same coarse colour-contact graph and two connected winding phases as before, regardless of the specified independent variations. For an individual shape, each entire core changes half its volume relative to the nominal checkerboard (the original two labels each occupied half of every cross section). The corresponding total compensating volume is at most half the sum of core volumes. Thus disagreement with the nominal checkerboard is at most $3V_{\max}$ as a fraction, with $V_{\max}=\pi\kappa^2\lambda_{\max}^2/12$ the largest one-edge core volume. Triangle and common-origin coupling give
$$
 D_8(A,B)\le8\,\frac{\pi\kappa^2\lambda_{\max}^2}{2}<10^{-4}. \tag{1}
$$
The topology proof in [the balanced construction](balanced.md) applies because every edge still has a nonempty central interval of one colour and two outer intervals of the other. On a finite-radius tube, this is a geometric alteration to the specimen; it is not a statement about noise of a measuring instrument or arbitrary cracks. The equal cut size is for the **specified coarse unit-edge contact graph**, not a six-neighbour cut of a rounded sample.

## 1. An explicit upper trial in dimensions two and three

In the unmodified checkerboard assign on each high cube the constant $m_i$ equal to its centre's $x$ coordinate in the lift. On a neighbouring low cube the desired adjacent high values on its faces are $m-1,m+1$ for the two faces normal to the $x$ axis, and $m$ for all its other faces, where $m$ is that low cube's centre coordinate. Use unit-cube coordinates $x,y,z$ within that cube. For a face $F$ use the weight $d_F^{-1}$, where $d_F$ is the distance to the face plane, to interpolate between these face values:
$$
 U_0-m=(2x-1)\frac{P_x}{P_x+P_y+P_z},\qquad P_x=(x(1-x))^{-1}, \tag{2}
$$
with the $z$ term omitted in 2D. This smoothly matches each face away from edges. In both dimensions the only problematic contacts are the alternating ones.

For a 3D edge use $R(t)=\kappa\min(t,1-t)$ and a 2D cross section; for a 2D corner use $R_2=1/16$ and an ordinary disk. On the circle of outer radius $R$ prescribe the angular function $U_b$ that equals the constant high values on their sectors and is linear in angle on both low sectors. Extend $U_b$ unchanged in radius down to the rim $\lambda R$ of an **all-low** core. Its annular transverse cost per unit length is exactly $4\eta\,\Delta^2\log(1/\lambda)/\pi$, where $\Delta$ is the high-value difference. In the core use the same angular data, with the nonconstant part multiplied by $(r/(\lambda R))^{\sqrt3/s}$, $s=\pi/2$. Its transverse energy is $2\eta\,\Delta^2/\sqrt3$. The axial charge in the tube is at most $\kappa^2\lambda^2$ times this latter energy in 3D, because after radial change of variables it is the weighted radial derivative part with multiplier $(r/R)^2(R')^2$; the annular extension has no axial derivative. In 2D there is no axial charge.

On the **low** portion of $R<r<2R$ glue $U_b$ to $U_0$ using $\chi=r/R-1$:
$$ U=(1-\chi)U_b+\chi U_0. \tag{3} $$
The high parts of this collar remain constant. The collars at different contacts do not overlap. Traces on the original high–low faces agree, including across all radial boundaries. Boundedness and square-integrability of the gradient near vertices and axes give an admissible affine-periodic field (the integrability is explicit in the estimates below). On the exterior use $U_0$ in low and the specified constant in high. Adding high material afterwards does not change admissibility.

### The collar costs

In one low sector write $U_{\rm pair}$ for interpolation by just the two adjacent face weights. Its interpolation fraction differs from the linear angular fraction by less than $1/20$: with $u=\theta-\pi/4$ the difference equals $\tfrac12\tan u-\tfrac2\pi u$. On $0\le u\le\pi/4$, use $\tan u\le(4/\pi)u$ by convexity and $\tan u\ge u+u^3/3$ by integration of $\tan^2 u\ge u^2$. The resulting cubic upper bound has maximum $\frac23 a\sqrt{2a}$, where $a=2/\pi-1/2<0.137$; this is less than $1/20$. The other half follows by the odd symmetry.

In a 3D collar the two adjacent face weights sum to at least $2\sqrt2/r$, the two far transverse weights to at most $16/7$, and the two axial face weights to at most $2/d$ with $d=\min(t,1-t)$ and $r\le2\kappa d$. For an edge *not* parallel to $x$, one adjacent face value is $m$ and one is $m\pm1$; the only nonzero other deviation from $m$ is the far x-face weight, $\le8/7$. Hence
$$
 |U_0-U_b|\le\frac1{20}+\frac{r}{2\sqrt2}\left(\frac{24}7+\frac2d\right)<\frac25 .
$$
For an edge parallel to $x$ the two adjacent values coincide; the magnitude of the axial numerator in $U_0-m$ is at most $1/d$, giving $|U_0-U_b|\le\kappa/\sqrt2<1/10$. In 2D similarly the two far faces sum to at most $16/7$ with far-x contribution $\le8/7$, yielding $|U_0-U_b|\le1/20+(24/7)(1/8)/(2\sqrt2)<1/4$.

In dimension three $|\nabla \chi|^2\le (1+4\kappa^2)/R^2$, and in dimension two it is $1/R^2$. A low sector has angle $s$. Its integral of $|\nabla U_b|^2$ in the collar is $\Delta^2\log 2/s$. Apply
$$
 |\nabla U|^2\le(1+a)[(1-\chi)|\nabla U_b|^2+\chi|\nabla U_0|^2]
 +(1+1/a)|U_0-U_b|^2|\nabla\chi|^2,\quad a=\tfrac14 .
$$
Let $I_d$ enclose $\int|\nabla U_0|^2$ over one low cube/square outside the outer tubes/disks, including the collar. Since half the original cell is low, the exterior energy per cell volume is bounded by $\eta E_d$, with
$$
\begin{split}
 E_2&=\tfrac58(I_2+4\log2/s)+\tfrac52\cdot\tfrac32s\cdot4(1/4)^2,\\
 E_3&=\tfrac58(I_3+8\log2/s)
       +\tfrac52\cdot\tfrac32s(1+4\kappa^2)\bigl[4(1/10)^2+8(2/5)^2\bigr].
\end{split} \tag{4}
$$
Indeed four corners have $|\Delta|=1$ in 2D; eight of the twelve edges of a low cube have $|\Delta|=1$ and four have $\Delta=0$. The radial area factor from the collar is $3R^2/2$ per angular unit. In the unweighted contact energy per cell volume the corresponding $\sum \Delta^2$ is one in 2D and two in 3D. The bulk formula includes all exterior values of $U_0$, so the collar amount charged for its gradient is not added a second time.


## 2. Bounds after the central reversals and compensation

For a shape in the second regime let $T$ bound $\log(1/\lambda_{\min})$ from above. Denote the maxima by $\lambda_{\max},h_{\max}$; set these also to the actual parameters for the nominal regime. The underlying all-gap trial in 3D has energy at most
$$
 \eta E_3 + 2\eta\left[\frac{4T}{\pi}+\frac{2}{\sqrt3}(1+\kappa^2\lambda_{\max}^2)\right].
$$
Its radial inner-disk profile has the same gradient when the coefficient is increased from $\eta$ to one in the short middle slice. The extra *unweighted* core energy per unit length and per $\Delta^2$ is bounded by $(2/\sqrt3)(1+\kappa^2\lambda_{\max}^2)$. Summing the length $2h_j$ gives an additional cost at most $4h_{\max}(2/\sqrt3)(1+\kappa^2\lambda_{\max}^2)$.

The compensating hemispheres are away from all collars. On one such hemisphere two transverse-coordinate distances to their boundary planes are at least $3/8$; for every pair of coordinate directions at least one distance is therefore $\ge3/8$. For (2) let $\theta_x=P_x/(P_x+P_y+P_z)$, $\alpha=\min(P_x,P_y)$, $\beta=\min(P_x,P_z)$. Differentiation gives
$$ |\nabla U_0|^2 \le (2+\alpha+\beta)^2+\alpha^2+\beta^2
                 \le 12+4(\alpha^2+\beta^2)<240
$$
on each hemisphere, using $P_i\le2/\min(x_i,1-x_i)$. The volume fraction of all added hemispheres is at most $\pi\kappa^2\lambda_{\max}^2/8$. The sum of these terms is the explicit B upper bound.

## 3. A lower bound from slices of A

For each unit layer perpendicular to $z$, use slices with
$$ d=\min(t,1-t)\in[1/16,\ 1/2-1/128], \quad t=z\bmod1 .$$
Their volume fraction is $55/64$. They miss all horizontal edge tubes (whose outer radius is at most $1/16$), the vertical central reversals (half-length $<1/128$), and the face-centre hemispheres (radius $<1/128$; equation (3) of the balanced construction even for independent edits). The slice of the complement of A, translated by one cube, is a 2D checkerboard with all its low gap disks having radii at least $\lambda_{\min}\kappa d$. These statements hold for either choice of symmetry centre and whether or not the individual edge parameters are uniform.

In that slice use the 2D upper trial of §1, with constant disk radius $\lambda_{\min}\kappa d$ and outer radius $1/16$. Enlarging a gap beyond that disk only reduces the trial energy, by monotonicity in the coefficient. The logarithmic thickness is $\log(1/\lambda_{\min})+\log(1/(2d))$. If $V$ is this trial with mean field $e_y$, then $J=(\partial_y V,-\partial_x V)$ is an admissible divergence-free current of mean $e_x$ **in the actual two-dimensional slice**. Translate it back as needed. Its reciprocal-weighted energy on the A slice is the Dirichlet energy of $V$ in the complementary slice divided by $\eta$, since complementary coefficients multiply to $\eta$. Weighted Cauchy–Schwarz gives the directional lower bound
$$
 k_{\mathrm{A,slice}}(e_x)\ge
 \frac{1}{E_2+\tfrac4\pi[T+\log(1/(2d))]+\tfrac2{\sqrt3}}. \tag{5}
$$
For any 3D admissible potential, drop its nonnegative $z$-gradient part. The remaining in-plane energy on almost every $z$-slice is an affine-periodic trial for that slice, so integrating (5) gives a 3D lower bound. No need to glue the slice currents into a reciprocal result for the 3D tensor.

The eligible average of $\log(1/(2d))$ is less than $0.73$. In fact its integral up to $d=1/2$ is $7/16-(\log 8)/16 < 5/16$; the eligible half-interval length is $55/128$. Use $\log 8>2$ from $3\log 2=6\operatorname{atanh}(1/3)>6(1/3+1/81)$. Jensen for the reciprocal shows
$$
 k_A(e_x)\ge \frac{55/64}{E_2+\tfrac4\pi[T+0.73]+\tfrac2{\sqrt3}}. \tag{6}
$$

## 4. Exact rational integration bounds and verified table

The only remaining nontrivial integrals are $I_2,I_3$ of (2). The script uses reflections to restrict to coordinates of distance to a nearest vertex, in $[0,1/2]^d$. Split according to the largest coordinate $r$ and put the others equal to $r u,r v$ in 3D, or $ru$ in 2D. The Jacobian is $r^{d-1}$. In 3D only the outer tube along the largest axis can meet this sector; its exclusion is $u^2+v^2\ge\kappa^2$. In 2D the exclusion of the outer disk is $r^2(1+u^2)\ge R_2^2$.

Writing $q_i=x_i(1-x_i)=r p_i$, $p_i=u_i(1-r u_i)$, cancels the apparent singular factor in $r\nabla U_0$. For example with $D=p_xp_y+p_xp_z+p_yp_z$ and $a_i=1-2r u_i$,
$$
 r (U_0)_x=2r\,\frac{p_yp_z}{D}+a_x^2\frac{p_yp_z(p_y+p_z)}{D^2},
 \qquad |r(U_0)_y|=a_xa_y\frac{p_xp_z^2}{D^2},
$$
and similarly for $z$; the corresponding two-dimensional expressions are in `term2`. In 3D the quantity to integrate on each parameter box is $|r\nabla U_0|^2$; in 2D it is $|r\nabla U_0|^2/r$. On each included box use $p_i^{\rm lo}=u_i^{\rm lo}(1-r^{\rm hi}u_i^{\rm lo})$ and the analogous upper bound, valid since $0\le r\le1/2$. Bound each nonnegative numerator upwards and denominator downwards. Exclude boxes wholly within the removed radius, and charge full boxes whenever they can intersect the remainder; the denominators used otherwise are all strictly positive. The sums bound the continuum energy, rather than approximate it by samples. The rational calculation rounds each integrand upwards to a multiple of $2^{-22}$ before summing exact box measures. In 3D the largest-$y$ and largest-$z$ regions give identical integrals by reflection of the two transverse coordinates. The checker verifies the surviving counts, integration and comparisons.

With the default box subdivisions, $I_2\le 54430949483/6442450944$ and $I_3\le 9319359714017/463856467968$. Use $\pi\in(157/50,22/7)$, $\log2<7/10$, $2/\sqrt3<6/5$, and bound $T$ by the positive exponential series test. The exact bounds and divisions are in [finite-checks.txt](finite-checks.txt); these thresholds are rounded **down**.

| Local contrast $c$ | Nominal parameter rule: strict A/B lower bound | Fixed-geometry, independent prescribed edits: strict A/B lower bound |
|---:|---:|---:|
| 1,000 | 1.04 | 1.37 |
| 10,000 | 8.04 | 11.82 |
| 100,000 | 63.36 | 48.81 |
| 1,000,000 | 511.8 | 71.02 |

For example, in the fixed-geometry family and at $c=10^4$, all valid A cells have $k_A(e_x)>0.05312$ and all valid B cells have $k_B(e_x)<0.004491$ in this normalization. The guaranteed comparison is directional for independently chosen asymmetric edits. Neither table claims robustness outside this structured geometry, a finite error for arbitrary samples, minimum manufacturing feature sizes in physical units, or actual conductivity measurements.

Run `python3 -B finite_contrast.py`. It uses only the Python standard library and rational arithmetic for all assertions; decimals printed in the log are descriptive. The numerical step is an upper enclosure of a known analytic trial, not a discretized solve replacing the partial differential equation.
