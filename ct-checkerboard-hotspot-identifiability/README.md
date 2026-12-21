# Exact two-point matches can have bounded versus diverging peak field at fixed contrast

Research draft, author-side checked. Two smooth-interface periodic binary conductors have the same half volume, identical **all-real-offset oriented two-point phase laws**, and the same interface, yet after regularizing their common junction at scale eps, the peak electric field under the same affine unit-cell load grows as eps^{gamma−1} in A and stays bounded in B. The contrast K>1 is fixed, with \(\gamma=(4/\pi)\arctan K^{-1/2}<1\). The result is for static scalar conduction; it is not a breakdown or fatigue criterion. In particular the two samples need not have the same effective conductivity tensor.

## 1. Arrange one junction, preserve the loading symmetry

On the unit torus use the sign of sin(2 pi x)sin(2 pi y) near the origin, high in quadrants I and III. In the untreated checkerboard there are four crossing nodes. Resolve the other three by smooth local level perturbations: put equal positive bumps near (1/2,0) and (0,1/2), and a separate negative bump near (1/2,1/2). Use small disjoint supports, each bump constant near its critical point, and preserve invariance under coordinate swap and simultaneous sign reversal. For small amplitudes the only old critical zeros outside the origin are gone: away from the small critical-point neighborhoods the original zero interfaces have a gradient bounded away from zero; inside the constant cores the shifted critical values are nonzero. The remaining interface is smooth outside the single origin junction. Tune the negative amplitude against the chosen sufficiently small positive one to keep the high phase at exactly 1/2. This follows from continuity and strict local area changes of opposite signs; fix a small negative amplitude with a nonzero area decrement before choosing the positive amplitude small enough, then use the intermediate value theorem. No modification touches an origin disk on which the phases are exactly quadrants.

Define B as the phase complement of A, both at the same K: measuring phase 1 rather than phase 0 swaps which constituent has conductivity K. At any real lag r, if V is the high indicator,
\[
 \int(1-V(x))(1-V(x+r))\,dx
 =1-2\int V+\int V(x)V(x+r)\,dx=S_2(r).
\]
Mixed-label pair laws follow. This is an exact oriented, periodic continuum relation, not an isotropic bin coincidence. It uses the prescribed half fraction. The interface geometry itself is identical across the two samples.

For each sample let \(u(x,y)=x+y+\chi(x,y)\) be the affine-periodic potential with mean-zero corrector. Both samples have the two spatial reflections stated above. Uniqueness implies u(x,y)=u(y,x) but u(−y,−x)=−u(x,y). Thus u=0 on x+y=0 and u=1 on x+y=1 by affine translation. On the cylinder strip between those lines modulo tangent translation by (1,−1), the maximum principle gives 0<u<1 in the interior. In particular inside a small sector −pi/4<theta<pi/4 of the origin disk it is positive, with Dirichlet data zero on the lower radial face and even (Neumann) symmetry on the upper radial face.

## 2. Same junction geometry, different angular exponent

Across theta=0 inside this sector, A has conductivity 1 in the lower half and K in the upper. Use an angular separated mode r^gamma Phi(theta) satisfying
\[
 -(\sigma\Phi')'=\gamma^2\sigma\Phi,\quad
 \Phi(-\pi/4)=0,\quad\Phi'(\pi/4)=0,
\]
with continuity of value and normal flux at zero. The lower angular solution is a sine vanishing at its end, the upper a cosine with zero derivative at its end. At the interface their continuity and flux give
\[
 \tan^2(\gamma\pi/4)=1/K .
\]
The first exponent of A is gamma in (0,1). For B exchange the conductivities in the same boundary sector: its first exponent is \(4\arctan(\sqrt K)/\pi=2-\gamma>1\). Its mixed sector symmetry is unaltered. The nonnegative first angular eigenfunction is positive inside the sector. Since u>0 on the circular trace of any sufficiently small sector, its projection on that eigenfunction is nonzero for A (also for B).

For completeness, finite energy in the sector excludes negative-power radial terms, and the mixed angular problem has no constant mode. Expanding the circular trace in the weighted angular eigenbasis gives radial powers r^{gamma_l}, and orthogonality controls their energy. In A the energy norm in a small annulus r to 2r is comparable to r^gamma, with the first nonzero projection giving the lower bound. In B the energy norm in the corresponding small disk is O(r^{2−gamma}). These estimates follow directly from each separated term and the strictly larger subsequent exponents; equivalently compute the weighted radial/angle derivative contributions separately. Away from the origin there is only a smooth interface. Thus the ideal limit has a divergent local peak for A but not B.

## 3. Smooth equal-spectrum comparison with an actual small-scale cutoff

Choose a fixed smooth rounding template for the origin disk that agrees with the quadrants near the circle, preserves both reflections, and preserves the total high area inside the disk. Such a template can be constructed from xy: introduce a small positive core shift to avoid the critical zero at the origin; compensate its arbitrarily small area increase by negative symmetric bumps near isolated regular-axis arcs in an outer subannulus. Those regular arcs stay smooth under small shifts, and continuity and strict local area response give an exact compensating amplitude. The perturbed core is smooth by the same gradient argument used for the other nodes. Scale this one template into a radius-eps disk of the original torus pattern, taking B to be exactly its complement. Then all interfaces in both sampled coefficients are smooth; half fraction and all exact pair laws are kept for every eps.

Compare rounded and ideal cell solutions at the same load. The coefficient changes only in the eps disk. Subtracting weak corrector equations and testing against the periodic difference gives
\[
 \|\nabla(u_\varepsilon-u)\|_2
 \le C_K\|\nabla u\|_{L^2(B_\varepsilon)} .
\]
Thus the global gradient error is O(eps^gamma) for A and O(eps^{2−gamma}) for B. For A choose an annulus with radius M eps for a sufficiently large fixed M: its ideal energy norm is bounded below by c(M eps)^gamma which exceeds twice the error. Dividing the rounded annular energy norm by the square root of area gives the lower peak \(c\,\epsilon^{\gamma-1}\).

For the upper bounds, on a disk of a fixed several eps radii the rounded coefficient sees a fixed smooth-interface template on rescaling, so the local piecewise gradient estimate controls the peak by eps^-1 times the enlarged-disk energy norm. Outside that disk and near the junction, on annuli of radius r>=c eps cover by scaled disks whose coefficients have at most one straight interface. The same estimate, applied to the homogeneous difference in these common-coefficient regions or directly to the total local energy, gives O(r^{gamma−1}+eps^gamma/r) for A. For B the same expression uses exponent 2−gamma>1 and is uniformly bounded. Away from the origin fixed smooth-interface estimates and global energy bounds complete the argument. Consequently
\[
 \|\nabla u_{A,\varepsilon}\|_\infty\asymp\varepsilon^{\gamma-1},
 \qquad
 \|\nabla u_{B,\varepsilon}\|_\infty=O(1)
\]
for one common load on the whole torus. A rotated load need not have the same ordering. The scale cut-off is mathematical; no measurement of physical junction rounding or breakdown is assumed.

See [Li and Vogelius](https://sites.math.rutgers.edu/~yyli/LV.pdf) for piecewise smooth elliptic gradient bounds away from intersecting interfaces. Checkerboard transmission singularities and the phase-complement identity are classical ingredients; the comparison combines them in a smooth, exact-pair-matched, fixed-contrast material with a global periodic load and parameterized peak contrast. The exact checker brackets the exponents at K=4 (less than .60 versus greater than 1.40); it is not a finite-element peak survey.

    sha256sum -c SHA256SUMS
    python3 check.py | cmp - replay.txt
