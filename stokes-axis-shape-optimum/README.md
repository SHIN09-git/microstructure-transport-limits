# Exact axial Stokes permeability optimum at low porosity

**Author-self-checked research note.** This is a periodic continuum theorem, not a manufacturing or experimental claim. For a prescribed coordinate axis of the cubic cell, at a fixed pore volume fraction \(0<\phi\le1/\pi\), the maximum normalized no-slip Stokes permeability is
\[
       \max_Q k_x(Q)/L^2=\frac{\phi^2}{8\pi}.
\]
The only maximizers as measurable phase sets are circular straight tubes in that direction, up to translation and null sets. Moreover, near-maximizers at fixed \(\phi\) approach the class of those tubes in volume of symmetric difference. Neither the theorem nor its stability claim addresses an isotropic/all-direction optimum, higher porosity, shapes constrained to wind in all three directions, or manufacturing tolerances.

The main distinction from familiar pipe theory is that the competing pores can have arbitrarily varying cross-sections, include noncontractible loops in the cross-sectional torus, or be disconnected. No pipe ansatz is used for the upper bound. The argument also gives a stronger one-dimensional **upper certificate** if the cross-sectional area profile is measured; that profile does not give a lower bound. Relative to [Guest–Prévost's periodic maximum-permeability FEM optimization](https://doi.org/10.1016/j.cma.2006.08.006), this is a sharp analytic result for the one-axis low-porosity subproblem, not a claim to resolve their isotropic design question. [Torquato–Pham's exact coated-inclusion examples](https://arxiv.org/abs/cond-mat/0401131) establish sharpness of a particular correlation/void bound when that extra microstructural data is specified; this result optimizes over the axial unit cell using only volume. The disk profile is classical [Howards–Hutchings–Morgan, §7](https://users.wfu.edu/howards/papers/isoperimetricmonthly.pdf), and the straight-pipe equality value is Hagen–Poiseuille. We claim no priority over any earlier fixed-domain consequence of these facts.

## 1. Slice resistance without a tube assumption

Normalize \(L=1\) and viscosity to one. Work with zero-extended divergence-free \(H^1\) vector fields \(u\) on \(\mathbb T^3\) vanishing a.e. outside \(Q\). For classical no-slip pores the physical space is the zero-trace space; the relaxation to zero a.e. gives the same bound and includes the optimizer. Choose \(\int u_x=1\): by distributional divergence, \(\int_{\mathbb T^2}u_x(x,\cdot)=1\) for almost every \(x\). The reciprocal of the minimum of \(E=\int|\nabla u|^2\) at this normalization is \(k_x\); if no such flux exists, take \(k_x=0\). This is the compliance with a freely responding transverse mean, not a prescribed-vector-macroscopic-flux convention. In particular, no nonphysical assertion about off-diagonal entries is made.

Let \(A(x)\) be the measure of the section and \(I\) the flat square two-torus perimeter profile. Set
\[
    T(a)=\int_0^a \frac{v^2}{I(v)^2}\,dv,\qquad B(a)=T(a)^{-1},\quad
    B(0)=+\infty,\quad B(1)=0.
\]
For a scalar section field \(w\) supported on area at most \(a\), let \(m(t)=|\{|w|>t\}|\). Coarea and Cauchy–Schwarz on its level sets give \(E_\perp\ge\int I(m)^2/(-m'_{\rm ac})\,dt\) on the positive range. A second Cauchy–Schwarz and the monotone change of variables give
\[
  \left|\int w\right|^2\le \Big(\int m(t)\,dt\Big)^2
     \le E_\perp\int \frac{m(t)^2}{I(m(t))^2}(-m'_{\rm ac}(t))\,dt
     \le E_\perp T(a).
\]
A missing singular part of the distribution can only decrease the last integral. The estimate for all Sobolev fields also follows by the distribution form of coarea; use the nonnegative field \(|w|\), and interpret a zero denominator by the lower-semicontinuous convention. Thus
\[
 E\ \ge \int_0^1 B(A(x))\,dx+\|\partial_x u_x\|_2^2+\|\nabla u_\perp\|_2^2.
\]
For example, if for half the cell \(A=0.10\) and for the other half \(A=0.30\) (mean \(0.20\)), the profile-only upper is \(0.45\) times the optimal fixed-volume value. This is a certified upper for such data, not existence of an attaining pore with that discontinuous area profile.

## 2. A global supporting line and exact equality

With \(s=1/\pi\), the known profile has \(I(a)^2=4\pi a\) up through \(s\), then 4 up through \(1-s\), and then \(4\pi(1-a)\). Consequently \(T(a)=a^2/(8\pi)\) on the first interval, and \(T(a)=(2a^3+s^3)/24\) on the second. Their values and slopes match at \(s\), and the reciprocal on the second interval is strictly convex since \(2(T')^2-TT''=a(4a^3-s^3)/48>0\). The tangent to \(B\) at \(\phi\le s\) vanishes at \(3\phi/2\le3s/2<1-s\); beyond the second interval it is strictly negative and \(B\ge0\). Hence the tangent is a global lower bound, touching only at \(\phi\). Moreover, a compactness argument for the continuous gap divided by \((a-\phi)^2\), using the positive one-sided second derivatives at the possible join and divergence near zero, supplies \(c_\phi>0\) with
\[
 E-\frac{8\pi}{\phi^2}\ge c_\phi \|A-\phi\|_2^2+
        \|\partial_x u_x\|_2^2+\|\nabla u_\perp\|_2^2.
\]
For the circular cylinder of disk cross-section radius \(r=\sqrt{\phi/\pi}\), the unit-pressure axial profile is \(w=(r^2-|y|^2)_+/4\). Its integral is \(\pi r^4/8\), hence it realizes the upper bound.

In equality any normalized minimizing axial field is independent of \(x\), the transverse field is zero, and the scalar transverse section attains the coarea bound with support exactly \(\phi\). There is no lost positive interval of section area at jumps of \(m\), since \(v^2/I(v)^2>0\) for \(v>0\). Thus a.e. positive nonempty superlevel set lies below the disk/band transition even at \(\phi=s\), and must be a disk by isoperimetric equality. These sets are nested. Taking levels decreasing to zero and a convergent subsequence of centers shows their union is a single disk up to null sets. The original pore must agree with its cylindrical support since their volumes agree. On the disk the minimizing fixed-flux profile is the positive rescaling of the Poiseuille parabola by uniqueness in the scalar Dirichlet problem.

## 3. Near equality is geometrically rigid

At fixed \(\phi<1\), the Poincaré estimate is uniform in the pore shape, because on the complement \((1-\phi)|\bar u|^2\le \|u-\bar u\|_2^2\). Normalize the \(x\)-flux for a sequence whose permeability tends to the sharp value and take nearly minimum-energy fields. Their uniformly bounded \(H^1\) norms give a strong \(L^2\) subsequence. Its limit retains unit flux, divergence freedom and support of measure at most \(\phi\) (first use \(\{|u|>\epsilon\}\), then send \(\epsilon\downarrow0\)). Weak lower semicontinuity and the same shape bound force equality. To see the support cannot be smaller, the equality analysis applies to the limit thickness profile with mean at most \(\phi\), or use the strict increase of \(\psi^2/(8\pi)\) for any smaller support area \(\psi\le\phi\). The result is the positive Poiseuille field on a translated disk tube. On each compact subset of its interior the norm is bounded below, so \(L^2\) convergence forces the complement of each competing pore to occupy asymptotically zero measure there. Exhaust the tube interior and use equal total volume to get convergence of phase indicators in \(L^1\). Applying this to any putative sequence bounded away from every translate proves geometric rigidity. No explicit rate for set distance or topological rigidity is claimed.

The included rational checker audits the normalized tangent algebra and example (not a proof assistant encoding of the analytic theorem). Run `python3 check.py | cmp - REPLAY.txt`.
