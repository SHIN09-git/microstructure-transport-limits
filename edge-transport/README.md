# Three contact scales in periodic cubic voxel media

Research draft, not peer reviewed. The baseline is [the public transport summary at d02c746](https://github.com/SHIN09-git/microstructure-transport-limits/tree/d02c746897c33ac28ed1b53852ad8a19ee1de75b) and [the underlying construction snapshot at 3a046fa](https://github.com/SHIN09-git/square-lattice-seven-site-bound/tree/3a046fa9c25015c304639a0dca0393ad9658b623). This note studies different, arbitrary voxel cells. It is about the periodic **continuum** problem, not equality with a numerical resistor network, not a fabrication experiment, and not a priority claim.

## 1. The model and theorem

For an integer $L\ge1$, colour the unit cubes $i+[0,1]^3$, $i\in\mathbb Z^3$, periodically modulo $L$. Let $a_\eta=1$ on high cubes and $a_\eta=\eta$ elsewhere, with $0<\eta\le1$, and let
$$
 k_\eta(e)=L^{-3}\inf_{U-e\cdot x\in H^1_{\rm per}}\int_{[0,L]^3}a_\eta|\nabla U|^2 .
$$
No symmetry, volume fraction or registration prior is imposed. Put $\epsilon=\sqrt\eta$. The direction $e$ need not be a coordinate axis or a unit vector.

Every contact graph below is built in the lift; an edge joining cube $i$ to cube $j$ uses their actual lifted locations. A graph potential $z_i$ is affine-periodic: $z_{i+Lb}=z_i+Le\cdot b$. A **winding** is a path from $i$ to $i+Lb$, $b\ne0$, in the lifted graph. It contributes in direction $e$ precisely when $e\cdot b\ne0$. In particular, no flux condition should be inferred from just the connected components of the finite quotient.

- The face graph $F$ connects high cubes sharing a face.
- Around a unit lattice edge are four quadrants in a transverse slice. Call it alternating if the high cubes occupy precisely two opposite quadrants. Denote by $E$ the resulting set of links joining the two high cubes, counted once per unit lattice edge. Adding $E$ to $F$ gives exactly the connectivity of the full high face-or-edge graph: a nonalternating pair meeting along an edge is already face-connected in its four-cube neighbourhood.
- Let $g_\eta(e)$ be the normalized minimum energy over graph potentials on **all** cube centres, using all face edges of weight $1$ for high–high faces and $\eta$ for all other faces, and all links in $E$ of weight $\epsilon$:
$$
 g_\eta(e)=L^{-3}\min_z\left[\sum_{\text{faces }ij}w_{ij}(z_j-z_i)^2+
              \epsilon\sum_{\text{alternating edges }ij}(z_j-z_i)^2\right].
 \tag{1}
$$
A weight may be rescaled by an absolute factor without changing the following enclosure. No direct point-contact link is added.

**Theorem 1 (contrast-uniform comparison).** There are absolute $c_*,C_*>0$ such that
$$ c_* g_\eta(e)\le k_\eta(e)\le C_*g_\eta(e) \tag{2} $$
for every $L$, mask, $\eta$ and direction. The constants obtained here are not optimized. In particular (2) is not a claim of a twofold enclosure or fast computation.

If $F$ has no winding contributing in direction $e$, define the reduced network energy
$$ G(e)=L^{-3}\min_{\substack{z\text{ on high cubes, affine-periodic}\\
                                 z_i=z_j\text{ on high faces}}}
                    \sum_{ij\in E}(z_j-z_i)^2. \tag{3} $$
The affine constraints are consistent because all face-cycle displacements pair to zero with $e$. The minimum is attained in a finite-dimensional affine least-squares problem. Equality of lifts on $F+E$ is possible exactly when $G(e)=0$.

**Theorem 2 (fixed-mask high-contrast limit).**
1. If $F$ has a winding contributing in direction $e$, $k_\eta(e)$ tends to a finite strictly positive limit.
2. Otherwise
$$ k_\eta(e)=\sqrt\eta\,G(e)+O_{L,\mathrm{mask},e}(\eta). \tag{4} $$
In particular the square-root term is strictly positive if and only if $F+E$ has a winding contributing in direction $e$.
3. If neither graph has such a winding and $e\ne0$, then $k_\eta(e)/\eta$ tends to a finite positive limit. It equals
$$
 L^{-3}\min\left\{\int_{\rm low}|\nabla U|^2:
 U-e\cdot x\in H^1_{\rm per},\ \nabla U=0\ \text{a.e. on the high cubes}\right\}.
 \tag{5}
$$
A chain joined only at isolated shared vertices cannot give a square-root term. The geometry estimates in (4) are not asserted uniform as a face component grows with $L$. Formula (2), in contrast, is uniform.

## 2. The local alternating edge calculation

In a cross section of a tube of radius $R$ around an alternating edge, use polar coordinates and four arcs of angular length $s=\pi/2$. Let $v(\tau)$ be the difference between the two high-arc **angular means** of the trial potential at radius $r=R\exp(-\tau)$, $\tau\ge0$. The radial energy at each $\tau$ is at least $A_-=s|v'|^2/2$ by Jensen's inequality. For the angular energy, the mean of a function on one high arc minus its two-endpoint average is the integral of its angular derivative against $1/2-\theta/s$. The two endpoint averages differ by a signed half-sum of the low-arc jumps. Cauchy–Schwarz in the weighted angular energy therefore gives
$$ |v|^2 \le \left(2s/12+2s/(4\eta)\right)
                     \int_0^{2\pi}a_\eta |U_\theta|^2\,d\theta .
$$
The cross-sectional area cancels the factors from the gradient in logarithmic polar coordinates. Integrating the resulting two terms gives
$$
 \int_{\rm disk} a_\eta |\nabla_\perp U|^2
 \ge \frac{\epsilon}{\sqrt{1+\eta/3}}\, v(0)^2. \tag{6}
$$
Indeed $\int_0^\infty(A v'^2+Bv^2)\ge\sqrt{AB}\,v(0)^2$: integrate the derivative of $v^2$ on a sequence of finite intervals whose endpoints have $v\to0$; such a sequence follows from $v\in L^2$. The argument may first be applied to smooth potentials at positive radii, then by density and the trace estimate at the outer circle. It requires only the transverse part of the energy.

Conversely let $f(\theta)$ be $+1/2,-1/2$ in the two high sectors, respectively, linear in angle through each low sector. For high boundary values $b_+,b_-$ put $m=(b_++b_-)/2$, $\Delta=b_+-b_-$, and consider, at axial position $t$,
$$
 U=m+\Delta\,(r/R(t))^p f(\theta),\quad
 A=\int a_\eta f^2=\frac{s}{2}(1+\eta/3),\quad
 B=\int a_\eta |f'|^2=\frac{2\eta}{s},\quad p=\sqrt{B/A}.
 \tag{7}
$$
Its transverse energy per unit length is $\Delta^2( A p^2+B)/(2p)=
\epsilon\sqrt{1+\eta/3}\,\Delta^2$. The axial energy per unit length from moving $R(t)$ is $\Delta^2 B R'(t)^2/(2p+2)$. In particular for a Lipschitz taper with bounded slope this costs $O(\eta\Delta^2)$ even near its vanishing endpoints. We will also use
$$
 \int_0^{R(t)}\bigl(1-(r/R(t))^p\bigr)^2 r\,dr
 \ \le\ \frac{p^2R(t)^2}{4}.
 \tag{8}
$$
This follows from $1-x^p\le p|\log x|$ and $\int_0^1x(\log x)^2dx=1/4$. Thus in a high sector the departure from its outer value has squared-volume cost $O(\eta\Delta^2)$. Taking its pointwise bound instead would lose the square-root scale in the upper comparison.


## 3. A local-to-global trial construction

The same construction gives a uniform upper comparison and the leading upper coefficient. Write $R_0=9/10$, $\kappa=1/8$. At each lattice vertex $v$ consider its eight incident cubes (octants). On the vertex ball $B_v=B(v,R_0)$ no other cube is encountered. Define
$$
 A_v=\sum_{\substack{\text{faces between incident}\\\text{high cubes}}}(z_i-z_j)^2,\quad
 B_v^{\flat}=\sum_{\text{faces between incident cubes}}(z_i-z_j)^2,\quad
 C_v=\sum_{\substack{\text{alternating unit edges}\\\text{ending at }v}}
                               (z_{+}-z_{-})^2.
$$
The notation $B_v^{\flat}$ is a number, not the ball $B_v$. All these terms use the lifted graph values, including across the torus seam. For each local face component of high octants choose the mean $b_H$ of the values $z_i$ in the component. For any incident cube $i$ in that component,
$$ |b_H-z_i|^2\le7A_v,\qquad
 \operatorname{osc}^2(z_i:i\text{ incident})\le3B_v^{\flat}. \tag{9} $$
The first uses a path of at most seven high faces; the second uses the full octant cube graph, with paths of length at most three.

### Spherical filling on the punctured star

On the sphere of directions about $v$, remove (for now) the open caps with angle $\arctan\kappa$ around the alternating outgoing rays $\pm e_j$. These caps are pairwise disjoint. Prescribe $b_H$ on each closed high octant outside the open caps. On the lateral circle of each cap prescribe the boundary values $m+\Delta f(\theta)$ from (7) for the two adjacent high constants. These prescriptions agree at intersections. Distinct high components cannot touch on the retained sphere: a shared direction is either in a common face, or an axial ray where a high face path exists among the four incident cubes unless that ray is alternating and has been removed.

The data on this closed subset of the sphere are Lipschitz with constant $C\,\operatorname{osc}(z_i)$, with $C$ absolute. Here are details to rule out a hidden near-contact divergence. Distinct cap circles, distinct high components, and disjoint cap–octant pieces lie at positive separation; there are only finitely many octant patterns. On a cap circle the angular interpolation is uniformly Lipschitz. When a circle intersects a high octant, the data are constant on its matching transverse quadrant. The distance of a circle point to that octant is bounded below by the magnitude of any violated transverse sign-coordinate. For circle points angularly close to the quadrant this magnitude bounds the angular distance to it times a fixed factor; for points angularly farther (say by at least $\pi/4$) one violated coordinate has magnitude at least $\sin(\arctan\kappa)/\sqrt2$. This proves the cross-set Lipschitz estimate. Extend the data to the sphere by the infimum-of-cones formula $\inf_y[g(y)+C\,\operatorname{osc}|x-y|]$ and clip to the range of the incident values. In the empty-data case choose the mean of those values. This choice commutes with adding a constant.

### Use the same taper on both ends of each edge

For a unit edge use a common transverse radius
$$ R(t)=\kappa\min(t,1-t),\qquad 0<t<1, \tag{10} $$
where $t$ is distance along the edge from either endpoint. The tubes are disjoint up to null sets. For common endpoints this follows because two distinct axial cones of slope at most $2\kappa$ cannot overlap; for disjoint edge segments even their $2R$ tubes are separated (parallel edges are spaced by at least one; perpendicular edges without a common endpoint have segment distance at least one).

To map the tube in a vertex ball to its straight spherical cap, in the cone $r<2\kappa t$ preserve $t,\theta$ and use the piecewise linear radial map with knots
$$ (0,0),\quad(R(t),\kappa t),\quad(2\kappa t,2\kappa t), $$
and identity outside all such cones. It acts only about outgoing alternating rays. For $t\le R_0$ the radial stretch is at most $9$, the outer slope at least $1/2$, and the axial derivatives are bounded because $R(t)/t\ge\kappa/9$ and $|R'|\le\kappa$. The map preserves the octant and does not decrease distance to $v$. There is no conflict between the rays because the outer cones are disjoint. Evaluate the spherical filling on the mapped direction outside the tube, and (7) inside the tube with **its actual radius** (10). This defines $u_v$ on $B_v$. Outside the tube the gradient is $O(\operatorname{osc}/|x-v|)$ and vanishes on high cubes. Its square is integrable near the vertex in three dimensions. Across the lateral surface, the traces agree by construction. For $\eta>0$ the powers in (7) have locally square-integrable gradients at the tube axis; boundedness makes the deleted vertex or axis contribute no distributional derivative when gluing.

The energy of $u_v$ is at most $C(A_v+\eta B_v^{\flat}+\epsilon C_v)$. Indeed the angular filling costs at most $C\eta B_v^{\flat}$; in the tubes use (7) and $|\Delta|^2\le3[(z_+-z_-)^2+14 A_v]$. A second estimate, used for gluing, is
$$
 \int_{B_v} a_\eta|u_v(x)-z_{i(x)}|^2
 \ \le\ C(A_v+\eta B_v^{\flat}+\eta C_v). \tag{11}
$$
Here $i(x)$ is the cube of $x$. On the low phase both values lie in the range of incident values; on the high phase use (9) and the squared deviation (8). There is no use of a gradient of $z_{i(x)}$.

Define smooth-enough periodic partition weights $\phi_v$ by normalizing $(R_0^2-|x-v|^2)_+^2$. Their supports are the balls, their first derivatives are uniformly bounded because the nearest lattice vertex is at distance at most $\sqrt3/2<R_0$, and at most eight weights are nonzero. Set $U=\sum_v \phi_v u_v$. The local choices add the same affine jump under a lattice-period translation. Thus $U-e\cdot x$ is periodic and $H^1$. In the gradient, split $\sum\phi_v\nabla u_v$ from $\sum(\nabla\phi_v)(u_v-z_{i(x)})$, using $\sum\nabla\phi_v=0$ pointwise. Jensen and (11) give the desired bound after summing over $v$: each incident face term is counted four times, each alternating ray term twice, and $A_v+\eta B_v^{\flat}$ is at most twice the local weighted face energy. Minimize over $z$ to obtain the upper inequality in (2).

**Sharp upper coefficient.** Now choose $z$ minimizing (3), complete it arbitrarily on low cubes by affine-periodic values, and reuse this extension. All local high means equal the prescribed high values, since $A_v=0$. Every point inside a given tube belongs to no other vertex balls than those of its two endpoints: any other vertex is at distance at least $1-\kappa/2>R_0$ (use a transverse integer-coordinate distance, or an axial coordinate outside the unit segment). The two profiles (7) coincide with the same $R$, $\Delta f$ and $m$, so their weighted sum equals that one profile **exactly** throughout the tube. No high blending cost occurs outside the tubes, where every nonzero $\phi_v$ uses the identical high value $z_{i(x)}$ there. On the complement the low energy is $O_{L,z}(\eta)$ by the stated filling and blend estimates. Integrating the whole length of each contact once gives
$$ k_\eta(e)\le \epsilon\sqrt{1+\eta/3}\,G(e)+O_{L,\mathrm{mask},e}(\eta). \tag{12} $$


## 4. Transfer from continuum energies to the graph

### A uniform lower comparison

For a smooth affine-periodic test function choose each graph value to be its average on the whole cube. Across a shared face these averages differ by an integral of the corresponding derivative along unit segments; Jensen followed by Fubini gives
$$ (z_i-z_j)^2 \le \int_{i\cup j} |\partial_n U|^2
$$
for the unweighted integrals (each point along matched segments has total weight at most one). Multiply by the smaller phase coefficient. For each alternating edge place a constant-radius cylinder of radius $1/8$ on its central half. Its four cubes contain the whole cylinder. A prism trace bound compares each high circular-sector mean along that half-edge to its cube average:
$$ \int_{1/4}^{3/4}|v(t)-(z_+-z_-)|^2\,dt
      \le C\int_{\text{two high cubes}}|\nabla U|^2. \tag{13} $$
For completeness, at radius $R$ average
$$ |U(R)-z|^2\le2|U(\rho)-z|^2+
           2\log 2\int_R^{2R}|\partial_r U(r)|^2r\,dr
$$
against $\rho\,d\rho$ on $[R,2R]$, then integrate in angle and in axial position. Apply the unit cube Poincaré inequality to the first integral (here $R$ is fixed); Jensen over the sector gives (13). Estimate (6) and $\epsilon\le1$ therefore bound $\epsilon (z_+-z_-)^2$ by an absolute multiple of the energy in the four incident cubes. A cube has six faces and twelve edges. On summing the local estimates each cube is charged only a bounded number of times, including under periodic wrap, proving $g_\eta(e)\le C k_\eta(e)$. This step does not assume cylinders or faces energetically independent.

### Control the sharp lower coefficient without cutting off edge length

Remove the tapered tubes (10) around **all** twelve edges of a unit cube, not only alternating ones, and let $D$ denote the retained high-cube domain. Put $m_i=\operatorname{avg}_Q U$ on the central subcube $Q=[3/8,5/8]^3$ of each translated cube. Write $E_D(i)=\int_D|\nabla U|^2$. There are absolute constants in
$$
 \int_D|U-m_i|^2 \le C E_D(i),\qquad
 \int_D \frac{|U-m_i|^2}{\operatorname{dist}(x,\{\text{cube vertices}\})^2}
           \le C E_D(i). \tag{14}
$$
Here is a direct verification. The cube remainder is star shaped with respect to every point of $Q$. At a cube edge take inward nonnegative transverse coordinates $y,z$, axial coordinate $t$, and put $n=(y,z)/\sqrt{y^2+z^2}$. Outside its tapered tube, the transverse projection along $n$ is at least $\kappa\min(t,1-t)$, while the projection of any point in $Q$ is at least $3/8$. On the segment to $Q$, bound $\min(t,1-t)$ by the same affine branch (either $t$ or $1-t$) that it uses at the first endpoint; the branch value at the $Q$ endpoint is at most $5/8$. Thus the segment remains outside this tube, and likewise all the others. Jensen along the segment, averaged over $Q$ and $D$, proves the first inequality: for the first half change variables in the $Q$ endpoint and for the second half in the $D$ endpoint; the Jacobian factors are bounded by $2^3$.

For the second inequality, near a vertex, within radius $1/4$, $D$ is exactly radial over a subset of the octant sphere. This holds since the three incident tubes are straight cones there, and other tubes do not reach the neighbourhood. On each ray multiply $U-m_i$ by a radial cutoff equal to one in radius $1/8$ and zero at radius $1/4$. The one-dimensional inequality $\int_0^\infty |h|^2\,dr\le4\int_0^\infty r^2|h'|^2\,dr$ follows by integrating the derivative of $r h^2$ and Cauchy–Schwarz (start at $\delta>0$, drop the nonpositive lower boundary term, then send $\delta$ to zero). With three-dimensional spherical measure this gives the weighted estimate in the small ball. Its cutoff term, and the part at distance $\ge1/8$ from all vertices, are controlled by the first inequality. This is the place where the vertex has different behaviour in dimension three.

The high portions of $R(t)<r<2R(t)$ lie in $D$: the $2R$ cones from different edges are disjoint, and the annulus is within the incident cube sector. Use the radial trace estimate just above (13) at each $t$ with the actual $R(t)$. The inverse square of $R(t)$ on this annulus is at most $(1+4\kappa^2)/\kappa^2$ times the inverse squared distance to the nearer axial endpoint, hence bounded by a constant times the weight in (14). Thus the estimate with $m_+,m_-$ in place of $z_+,z_-$ holds over the **whole** edge:
$$
 \int_0^1 |v(t)-(m_+-m_-)|^2\,dt
   \le C\bigl(E_D(+)+E_D(-)\bigr). \tag{15}
$$
Also, for two face-neighbouring high cubes, the difference of their $m_i$ has square at most $C(E_D(i)+E_D(j))$. Use the trace on a common central face square, bounded via integration along its inward normal and the first inequality of (14), in rectangular prisms lying in $D$ on each side. The two traces are equal there.

Choose a spanning forest of face components in the quotient and lift each root-to-cube path. Assign $z^0$ constant along these lifted paths, taking $z^0=m_{\rm root}$ at each lifted root; define the remaining values by affine-periodicity. The non-tree edges impose no additional constraint because $e$ pairs to zero with all face winding vectors. Pathwise Cauchy–Schwarz and the preceding face estimate give squared deviations $|m_i-z^0_i|^2$ bounded by the corresponding finite sum of $E_D$ with a constant depending only on the fixed graph. Using (15) on all alternating edges gives
$$
 \sum_{ij\in E}\int_0^1 \big|v_{ij}(t)-(z^0_i-z^0_j)\big|^2\,dt
       \le C_L E_{\rm free},\qquad E_{\rm free}=\sum_{\text{high }i}E_D(i). \tag{16}
$$
Ordering of each contact is chosen consistently with $v$. $C_L$ can depend on the fixed mask. The energy $E_{\rm free}$ does not overlap the alternating tubes. Combining (6) and (16), using $\|\Delta\|^2=\sum (z^0_i-z^0_j)^2\ge L^3 G(e)$, and completing the square in $\oplus_{ij} L^2(0,1)$ yields
$$
 k_\eta(e)\ge \frac{\epsilon\,G(e)}{\sqrt{1+\eta/3}+C_L\epsilon}. \tag{17}
$$
The estimates for smooth $U$ extend to the periodic $H^1$ infimum by density; no assumption of regularity at the lattice vertices is made. Equations (12) and (17) prove (4).

## 5. Other scales and eigenvalue counts

The finite graph sums are nonnegative quadratic forms after each minimization. Minimizing just the high-face sum has kernel exactly the directions orthogonal to all face windings. The corresponding face-plus-edge sum (all these weights one) has kernel given by orthogonality to the enlarged winding span. These statements follow from affine lift constraints around cycles and least-squares attainment, including loops with displacement across a period. Thus a contributing face winding gives a positive uniform lower bound from (2). The minimum $k_\eta(e)$ decreases as $\eta\downarrow0$, so it has a positive limit in that case. If $F+E$ has no contributing winding, $G(e)=0$ and (12) gives $k_\eta(e)=O(\eta)$. The constant-coefficient lower comparison gives $k_\eta(e)\ge\eta|e|^2$. For (5), rescale the energy by $1/\eta$, normalize the mean of $U-e\cdot x$, and use weak $H^1$ compactness of minimizing potentials. Their gradients on the high phase tend to zero in $L^2$. Weak lower semicontinuity on the low phase gives the lower limit; any field in (5) gives the upper limit for every $\eta$. Admissible fields in (5) exist by the upper trial with $G=0$. The restricted minimum is attained by the same compactness argument.

Let $r_F$ be the dimension of the span of face windings, and $r_E$ that for face-plus-edge windings. There are $r_F$ eigenvalues of order one, $r_E-r_F$ of order $\sqrt\eta$, and $3-r_E$ of order $\eta$, for each fixed mask. To verify this without incorrectly treating the two winding subspaces as eigenspaces, use the variational eigenvalue principle. The graph lower bound controls a positive constant on each unit vector in the face winding span, a positive multiple of $\sqrt\eta$ on the larger winding span, and $\eta$ in all directions. On the respective orthogonal complements, choose face-compatible or face-and-edge-compatible potentials **linearly** in $e$ (by a spanning forest). They give uniform upper bounds of order $\sqrt\eta$ and $\eta$ on the unit spheres there. This proves the counts, not fixed eigenvectors or coefficient matrices for the order-one branch.


## 6. Examples, finite checks and scope

| Period-2 mask; $i=(i_x,i_y,i_z)$ modulo 2 | Face winding rank | Face/edge winding rank | Leading coefficients $G(e_x),G(e_y),G(e_z)$ where applicable |
|---|---:|---:|---|
| $i_x+i_y+i_z$ even (cubic checkerboard) | 0 | 3 | $2,2,2$ |
| $i=(0,0,0)$ or $(1,1,1)$ (only point contacts) | 0 | 0 | $0,0,0$ |
| $i_x+i_y$ even, all $i_z$ (columns) | 1 | 3 | $1,1,$ face-winding |
| $i_x+i_y$ even, only $i_z=0$ (one sheet) | 0 | 2 | $1/2,1/2,0$ |

For the checkerboard, average a minimizing periodic correction over the parity-preserving translations. They act transitively on high cube centres, so it becomes constant, and the affine differences minimize the graph energy. There is one alternating contact per lattice edge. For each edge orientation, the two transverse signs occur equally, giving the sum of the two transverse squared direction components per unit volume. The total is $2|e|^2$. For the checkerboard columns the $z$-direction has positive face transport (indeed the arithmetic mean); in the horizontal plane the same graph symmetry gives $G(e)=|e|^2$. For the sheet the vertical edges occur in one out of every two layers, giving the additional factor $1/2$.

The point-contact mask has a 26-neighbour high-phase winding along **each** axis: for example in the lift use $(0,0,0)\to(1,1,1)\to(2,0,0)$ for the $x$-direction. Yet it has no high face or edge adjacency. All face graph weights in (1) are then $\eta$ and $g_\eta(e)=\eta|e|^2$. This is a direct control against substituting 26-neighbour percolation or treating vertex contacts as edge contacts.

Run `python3 -B contact_graph.py --self-test`. It uses only Python 3.10+ standard library. It checks the four examples by rational arithmetic, and all 256 masks of side 2. Winding ranks from the lifted spanning forest are verified separately as the rank increment on adjoining affine displacement columns to the incidence matrix. The high face-plus-alternating graph is checked against all high face-or-edge links. The coefficient solve enforces exact stationarity after contracting face clusters. This is a discrete checker; the field, trace and gluing arguments are analytic.

**Precedents.** The asymptotic coefficient $2$ for the regular cubic checkerboard is known: [Goncharenko and Silkin, Materials 19 (2026) 5346, Eq. (20)](https://doi.org/10.3390/ma19245346), citing earlier analyses, writes it as $\widetilde{\sigma}(q)\sim2\sqrt q$ for phase coefficients $1,q$. It is a check, not a novelty claim. [Jylhä and Sihvola (2006)](https://doi.org/10.1109/TDEI.2006.1667733) give approximations and numerical calculations for regular 3D checkerboards. [Borcea and Papanicolaou](https://doi.org/10.1137/S0036139996301891) develop high-contrast network approximations; see also [Berlyand, Gorb and Novikov (2005)](https://doi.org/10.1007/3-540-26444-2_2) for 3D packed composites. The parent project gives [the 2D corner coefficient](https://github.com/SHIN09-git/square-lattice-seven-site-bound/blob/3a046fa9c25015c304639a0dca0393ad9658b623/corner-network/README.md) and [the 2D uniform graph enclosure](https://github.com/SHIN09-git/square-lattice-seven-site-bound/blob/3a046fa9c25015c304639a0dca0393ad9658b623/corner-graph-bridge/README.md). This note states a graph comparison for arbitrary 3D voxel masks and a fixed-mask coefficient, without using a 3D reciprocal identity. It does not assess priority over the general network literature.

**Scope.** The arrangement of exact cubical contacts is essential. Breaking a contact by a physical gap or replacing it by a finite neck is a different geometric limit. The constants in (4) can depend on the whole fixed cell; (4) is not a small-contrast error formula and must not be interchanged with a large-period limit. The graph needs a segmented spatial image, not just a list of aggregate correlations or component counts. The available field proof does not give a useful sharp numerical factor in (2), whereas the graph gives exact leading coefficients in (4).
