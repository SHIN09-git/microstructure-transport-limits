# Dilute periodic Stokes permeability: optimal leading coefficient and shape stability

**Author-self-checked research preprint; not independently reviewed.** Scope: unit cubic period, linear incompressible Stokes flow with impermeable no-slip solid, fluid viscosity 1. Solid volume $v$ tends to zero. These results are not a claim about the exact finite-volume optimizer, the low-porosity isotropic conjecture, or permeability measured in a real specimen.

## 1. Results and placement

Let $r=(3v/(4\pi))^{1/3}$. For smoothly bounded solid subsets $S\subset\mathbb T^3$, arbitrarily fragmented, with volume $v$, we prove
$$
\sup_{|S|=v}\frac{1}{3}\operatorname{tr}K(S) = \frac{1}{6\pi r}+ O(1)\quad (r\downarrow0).
$$
A periodic spherical solid attains this leading constant, hence the same asymptotic supremum applies to the class with isotropic $K$. The upper $O(1)$ is uniform over comparison shapes; the lower refers to the round example. If $S$ is asymptotically maximizing for the trace (whether isotropic or not), then $\inf_x |S\mathbin{\triangle} B(x,r)|/v\to0$. With $d=(1-6\pi r\operatorname{tr}K/3)_+$, the proof gives the coarse upper $C(\sqrt d+r^{3/8})$ on this normalized symmetric difference when both are small. This is volume stability, not Hausdorff, boundary, connectedness, or uniqueness at finite $v$.

A separate finite-volume inequality estimates $K$ from one scalar absorbing torsion field and an ambient Helmholtz projection, not a Stokes solve. In the notation below,
$$
 K \preceq T I-Q-R,\quad Q_{ij}=\int_{\mathbb T^3}\partial_i\psi\,\partial_j\psi,\quad
 R_{ij}=\int_S\nabla P((\psi-T)e_i):\nabla P((\psi-T)e_j).
$$
It is applicable with arbitrary pore topology in this smooth setting (finite scalar and solenoidal spaces suffice for much of the matrix proof). $R\succeq0$, and the projection deficit can be strictly positive. This inequality, together with capacity comparison, is the method, not a permeability approximation via formation factor.

### Relationship to prior literature

Torquato and Kim, [Acta Materialia 276, 120142 (2024), §6, eq. (64)](https://arxiv.org/html/2405.00057#S6), derive the same leading number for dilute periodic spheres and discuss optimal shapes under cubic constraints. We supply a shape-uniform comparison and volume stability, not a new numerical value for the sphere, and do not address their finite-porosity isotropic optimality conjecture. Torquato, [Phys. Rev. Lett. 64, 2644 (1990)](https://doi.org/10.1103/PhysRevLett.64.2644), proves $K\preceq T I$ in the relevant normalization; [p. 2646 footnote 13](https://torquatocpanel.deptcpanel.princeton.edu/wp-content/uploads/files/publications/papers/paper-62.pdf#page=3) explicitly reports the more restrictive scalar $k\le 2T/3$ for isotropic particle distributions via dilute normalization. We do not claim the scalar factor $2/3$ is new. Rubinstein and Torquato's variational upper-bound framework, reviewed by Torquato and Pham in [Phys. Rev. Lett. 92, 255505 (2004), eqs. (20)–(24)](https://arxiv.org/pdf/cond-mat/0401131#page=5), allows velocity trial fields satisfying the pore momentum equation, without imposing actual wall no-slip on those trial fields. Our pore-only projection energy is an evaluation within that framework: $P((\psi-T)e)$ satisfies the required pore momentum equation because $-\Delta\psi=1$ there and the Helmholtz correction is a gradient. The matrix identity and explicit positive residual fixture show the effect of this exact scalar-torsion choice, not a newly invented variational principle; the cited two-point void evaluation uses a different trial field. The mathematical inputs below include established small-volume and quantitative isocapacitary theorems and classical Stokes drag. The specific contribution asserted here is the shape-uniform periodic comparison and volume stability proof accompanying the known dilute spherical coefficient; we do not claim bibliographic priority or exclude an equivalent result not found in the checked sources.

## 2. Permeability as a projection

Velocities are $V=\{u\in H^1(\mathbb T^3;\mathbb R^3):\mathrm{div}\,u=0,\ u=0\text{ on }S\}$ (zero extension into solid). For a fixed force (e$, (e^\mathsf T K e$ is the supremum of $2\int e\cdot u-\int|\nabla u|^2$ over $V$. Stationary Stokes no-slip variational form uses the equivalent strain dissipation, since the integrated cross gradient vanishes on periodic solenoidal fields. In particular the quadratic value is zero for a direction with no net flux, and invertibility is not assumed.

Let $\psi$ be the scalar solution of $-\Delta\psi=1$ in pore, zero on solid, extended by zero, and $T=\int\psi=\int|\nabla\psi|^2$. For $u\in V$, $\int e\cdot u=\int\nabla(\psi e):\nabla u$. In the homogeneous Dirichlet inner product on the periodic mean-zero solenoidal space, $W=\{u-\overline u:u\in V\}$ is closed; for example, the standard periodic Poincaré inequality together with $u|_S=0$ bounds the constant part using positive solid volume. Mean-zero Helmholtz projection $P$ is orthogonal for this inner product, by its Fourier multiplier. Set $U_e=P((\psi-T)e)$. Completing the square gives
$$
 e^\mathsf T K e=\|\Pi_W U_e\|_{\dot H^1}^2
 =\|U_e\|_{\dot H^1}^2-\operatorname{dist}_{\dot H^1}(U_e,W)^2.
$$
Fourier gives $\|U_e\|^2=T|e|^2-\int|e\cdot\nabla\psi|^2$. Every $w\in W$ is constant in solid, so the distance squared is at least $\int_S |\nabla U_e|^2=e^\mathsf T R e$. This proves the matrix bound and $\operatorname{tr} K\le 2T$.

For an a posteriori scalar calculation, take conforming (p=0$ on $S$ and admissible $q$ with $-\operatorname{div}q=1$ tested weakly against pore scalar Dirichlet functions. Compatibility implies $\|\nabla(\psi-p)\|_2\le\|q-\nabla p\|_2$, because $q-\nabla\psi$ is orthogonal to these gradients. Applying the contraction property of $P$ and then retaining only the pore-region projection energy gives the rigorous bound
$$
 e^\mathsf T K e\le
 (\|\nabla P((p-\overline p)e)\|_{L^2(\Omega)}+|e|\,\|q-\nabla p\|_2)^2.
$$
In a computed result that still requires certified incidence, quadrature and projection errors; approximating $p$ alone does not certify the bound.

For sharpness of the factor in the anisotropic class, a flat fluid slab has $K=\operatorname{diag}(T,T,0)$; (R=0). For nontriviality of $R$, take a straight circular pore $D_a\times\mathbb T$, (0<a<1/2), aligned in $z$. Put $\Phi=(-\Delta)^{-1}(\psi-T)$. On solid, (\Delta\Phi=T$, and the $x$-component of (U_{e_x}) there is (\Phi_{xx}-T$. On solid strip (A=I_x\times\mathbb T_y$ of width (\ell=1-2a$, its average before subtracting $T$ is $T$, by integrating $\Phi_{yy}$ around the $y$ cycle. On (B=\mathbb T_x\times I_y$, it is zero by the $x$ cycle. Both strips avoid the disk, and $\Phi$ is independent of $z$. Their intersection area is $\ell^2$. Comparing each average to that over the intersection and applying the strip Poincaré constants $\le1/\pi$ yields
$R_{xx}\ge \pi^2\ell^2 T^2/4>0$.
No claim that this circle fixture has unknown transverse permeability; it simply demonstrates a strict matrix improvement.

## 3. Uniform dilute upper

(C_\mathbb T(S)=1/T$ is the mean-zero torus Dirichlet capacity of the solid: (f=1-\psi/T$ has zero mean, equals 1 on solid, and minimizes $\int|\nabla f|^2) under these constraints. For smooth solid, in distributions,
$$
 -\Delta f=\mu-C_\mathbb T(S)\,dx,\qquad
 \mu=C_\mathbb T(S)(1_S\,dx-(\partial_n\psi)\,d\sigma_{\partial\Omega}),
$$
with $n$ outward from pore. Positivity of torsion and the boundary maximum principle give nonnegative measure of mass $C_\mathbb T$. The periodic zero-mean Green $G$ is integrable, so $f=G*\mu$ gives $\|f\|_1\le\|G\|_1 C_\mathbb T$. These facts require neither uniform smoothness bounds of solid boundaries across the family nor a fixed number of components, only smooth individual domains.

If $C_\mathbb T\ge8\pi r$ the desired lower bound is trivial; otherwise it is $O(r)$. Set (t=A C_\mathbb T$ with $A$ sufficiently large and fixed so volume of (\{f>t\}) falls in the exact small-volume Euclidean isoperimetric regime, by the preceding (L^1) bound. For sufficiently small $v$, (0<t<1). By [Morgan–Johnson, theorem 4.4(b)](https://www.lehigh.edu/~dlj0/papers/morgan-johnson.pdf#page=17), in the flat three-torus the profile at sufficiently small volume equals Euclidean $I(s)=(36\pi)^{1/3}s^{2/3}$; comparison geodesic balls are embedded. If (s_0) is an admissible fixed small upper volume, coarea and Cauchy–Schwarz give
$$
 (1-t)^2\le \left(\int|\nabla f|^2\right)\int_v^{s_0}I(s)^{-2}\,ds\le C_\mathbb T/(4\pi r).
$$
For regular strictly varying levels this is the elementary product of the two integrals of (I(m)^2/(-m')) and ((-m')/I(m)^2) with $m$ the level volume; the general statement follows by standard monotone rearrangement of ((f-t)_+), or by approximation. Thus $C_\mathbb T\ge4\pi r(1-O(r))$ uniformly. Combine $\operatorname{tr}K\le2/C_\mathbb T$ with this bound.

For the matching sphere, extend the classical exterior Stokes translation field (v_e=e) into the sphere. Its exterior gradient energy is $6\pi r|e|^2$, and on a fixed annulus the field and gradient are $O(r|e|)$. Cut off in that annulus and correct divergence inside it by a fixed-annulus bounded right inverse, using zero integral of the cutoff divergence; the correction’s (H^1) norm is $O(r|e|)$. Hence the periodic corrected field has energy at most $6\pi r|e|^2+O(r^2|e|^2)$, equals $e$ on solid, and has mean $O(r|e|)$ (far field (O(r/|x|)) is integrable on the cell). The no-slip trial (u=e-v_e$ after cutoff/correction has Rayleigh quotient at least $1/(6\pi r)-O(1)$ for unit $e$. Cubic symmetry implies $K$ is scalar.

## 4. Stability in volume

Normalize the supported charge on any smooth solid $A$ to a probability (
u_A). Its Green potential on $A$ is the constant (T(A)), so it minimizes $iint G(x-y)d\nu(x)d\nu(y)$ over supported finite-energy probabilities: cross term is constant times the signed difference mass zero, remaining energy nonnegative by Fourier. For separated smooth subsets (A_1,A_2$ of $S$ at distance (d_0), mix their charges with weights proportional to capacities. The self energies sum to (1/(C_1+C_2)), and bounded cross Green gives
$$
 T(S)\le (C_1+C_2)^{-1}+C/d_0.
$$
Smooth inner subsets can always approximate the volume portions below; discard an arbitrarily small extra volume, never rely on regularity of grid cuts.

Fix small $\epsilon>0$, take cubic mesh side comparable to (L_0 r), and randomly shift it. Remove corridors of relative width $h=c\epsilon$ along all grid faces; one shift removes at most (C h v) of solid by averaging. If no ball of radius (C L_0 r) holds $(1-\epsilon)v$, no remaining box does. Group separated retained boxes into two groups each containing at least $\epsilon v/5) after inner approximation; total mass at least ((1-C'h)v). This can be done greedily or using a single box already of intermediate mass. The normalized sum ( (|A_1|/v)^{1/3}+(|A_2|/v)^{1/3}) exceeds $1+c'\epsilon^{1/3}$ for $h$ small as chosen. Compare their capacities using §3 uniform lower, and separation at least (c''h L_0 r). Taking $L_0=D\epsilon^{-4/3}$ with $D$ sufficiently large makes the cross term smaller than half the relative capacity gain. Absence of concentration therefore forces
$$
 (1-6\pi r\operatorname{tr}K/3)_+\ge c'''\epsilon^{1/3}-C r.
$$
Assume (d$ small and choose $\epsilon=B\max((d+r)^3,r^{3/4})$ with $B$ large enough: the required radius (C L_0 r) stays within a fixed small coordinate chart and such a deficit is impossible. Thus some chart ball holds at least $(1-\epsilon)v$. Take a closed smooth inner core (A$ of volume at least $(1-2\epsilon)v$. On pair displacements in this ball (G$ differs from the Euclidean fundamental solution by bounded regular part. Testing periodic Green energy of $S$ by the Euclidean equilibrium probability of $A$ yields
$$
 (1-d)/(4\pi r)\le T(S)\le\operatorname{cap}_{\mathbb R^3}(A)^{-1}+O(1).
$$
Therefore the core’s Euclidean capacity relative to that of its equal-volume ball exceeds one by at most $O(d+r+\epsilon)$. The [sharp quantitative Euclidean isocapacitary inequality](https://arxiv.org/abs/1901.11309) of De Philippis, Marini and Mukoseeva controls squared volume-normalized Fraenkel asymmetry by this relative excess. Compare $S$ with core, and the core’s equal-volume ball with radius $r$, costing $O(\epsilon)$. This proves the claimed coarse rate and stability. No capacity argument here favors exact geometry on length scales far below $r$.

## 5. Scope checklist

- Original source’s high-porosity coefficient agrees; independence is the uniform comparison and stability proof, not isolated sphere drag.
- Matrix assertion neither requires nor proves equality for arbitrary cubic finite-porosity cells.
- No low-porosity isotropic optimum, no simply-connected terminology claim, no exact finite-r maximizer.
- A pore-average mean survival time differs from whole-cell torsion by porosity and diffusivity factors. All displayed $T$ above means unit-diffusion whole-cell integral.
- This proof is analytic. Rational checks, where provided, check normalizations and simple slabs/cross-sections only; they do not formally verify PDE or cited theorems.

## Arithmetic replay

Run `python3 check.py | cmp - replay.txt` (standard library only). This checks simple analytic constants and exponents, not a computer formalization of the PDE, Green, or quantitative shape arguments. `sha256sum -c SHA256SUMS` checks the three frozen source/replay files.
