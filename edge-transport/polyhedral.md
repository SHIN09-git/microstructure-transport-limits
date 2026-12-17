# Multi-terminal edge laws in periodic polyhedral composites

Research draft, not peer reviewed. See the fixed [cubic result at 5e6c4e3f](https://github.com/SHIN09-git/microstructure-transport-limits/tree/5e6c4e3fd74a0f11564da000aed51a20eb94d5e2) for the special case of four right-angle sectors. This note treats other dihedral angles and more than two high sectors at one edge. It does not claim a uniformly accurate coarse network across degenerating tilings, or solve the physical interface problem.

## 1. The tiling and reduced contact matrix

Let a periodic, face-to-face tessellation of $\mathbb R^3$ consist of compact convex polyhedral cells with nonempty interiors, finitely many cells per period, and a full-rank translation lattice. Faces, edges and vertices are those of that finite geometric complex; a face subdivision may be treated as part of this complex. Every open edge has positive length and a fixed cyclic list of transverse sector angles. All statements hold with the tessellation fixed. Colour the cells high or low and put $a=1,\eta$ on the two colours. With period-cell volume $V$, let $k_\eta(e)=\inf_U V^{-1}\int a|\nabla U|^2$ for $U(x+b)-U(x)=e\cdot b$ on period translations.

High cells joined across faces of positive area form the high face graph, using lifts and their winding displacements. At an edge, merge consecutive high sectors into groups $1,\dots,m$ with angular widths $\theta_i>0$, and denote the intervening low angular widths by $\phi_i>0$, following the cyclic order (index $m+1$ means index 1). Edges with $m\le1$, or no low sector, have no reduced contact contribution: all their high sectors are already joined across incident faces. For the others put
$$
 M=\operatorname{diag}(\theta_1,\ldots,\theta_m),\qquad
 w^\top L w=\sum_{i=1}^{m}\frac{(w_{i+1}-w_i)^2}{\phi_i},\qquad
 Q=M^{1/2}\bigl(M^{-1/2} L M^{-1/2}\bigr)^{1/2} M^{1/2}. \tag{1}
$$
The square root is the nonnegative symmetric matrix square root. In $m=2$ the two low gaps both contribute to the cycle energy. On a group, the assigned value of any face-compatible graph potential $z$ is unambiguous, since consecutive high sectors share faces in that edge's neighbourhood. Let $z_j$ be this vector at edge $j$ of length $\ell_j$.

Assume first that no winding of the high face graph pairs nontrivially with $e$. Then the affine-periodic assignments constant across high faces exist. Define
$$ G(e)=V^{-1}\min_z\sum_j \ell_j\, z_j^\top Q_j z_j. \tag{2} $$
Use each geometric edge once, retaining physical translation displacements. The minimum exists by finite-dimensional least squares. By (1) the kernel of each $Q_j$ is the constant vector. Thus $G(e)>0$ precisely when the graph obtained by also joining high cells sharing a positive-length edge has a winding displacement with nonzero pairing with $e$.

**Claim.** With the tessellation and colouring fixed, as $\eta\downarrow0$,
$$
 k_\eta(e)=\sqrt\eta\,G(e)+O_e(\eta^{5/8}) \tag{3}
$$
in directions with no contributing face winding. The upper error can be $O_e(\eta)$. If $G(e)=0$, then $k_\eta(e)=O_e(\eta)$, and for $e\ne0$ the quotient $k_\eta(e)/\eta$ has a finite strictly positive limit. If a face winding contributes, the conductivity tends to a strictly positive limit. All implicit constants may also depend on the fixed tiling, colouring and period. There is no contrast-independent comparison claim for arbitrary polyhedral geometry.

## 2. An edge is a matrix-valued contact, not necessarily a two-terminal resistor

On a transverse disk of fixed radius $R$ around an edge, use $\tau=\log(R/r)$. Let $h_i(\tau)$ be the angular mean of $U$ on each high group. Radial Cauchy–Schwarz gives the lower energy $\int h'^\top M h'\,d\tau$.

For the angular part, compare each difference $h_{i+1}-h_i$ to the jump across low gap $i$. The latter, divided by $\sqrt{\phi_i}$, has squared norm bounded by the unweighted low angular derivative energy. The error vector consists of each adjacent high endpoint's difference from its high-sector mean, divided by $\sqrt{\phi_i}$. By the one-dimensional Poincaré/trace identity on each high arc and the finite positive angles, its squared norm is at most $C_\theta$ times the high angular derivative energy. Applying Cauchy–Schwarz to the sum of those two vector norms, with weights $\eta,1$, gives
$$ h^\top L h\ \le\ (\eta^{-1}+C_\theta)\int a\,|U_\theta|^2d\theta . \tag{4} $$
This bound retains the leading low-derivative coefficient, rather than losing a factor of two. The radial/angle measure is exactly the logarithmic-polar strip measure. Set $A=M^{-1/2}LM^{-1/2}$ and diagonalize it on the vector $M^{1/2}h$. In each nonzero mode the scalar half-line energy $\int(v'^2+\gamma^2v^2)$ is bounded below by $\gamma v(0)^2$, by integration of the derivative of $v^2$ (finite energy supplies a subsequence with $v\to0$). The constant mode costs a nonnegative amount. Thus the transverse energy is at least
$$ \frac{\sqrt{\eta}}{\sqrt{1+C_\theta\eta}}h(0)^\top Q h(0). \tag{5} $$

For a trial with outer high values $z$, let
$$ h(\tau)=M^{-1/2} \exp(-\sqrt\eta\ \tau A^{1/2})\,M^{1/2}z. \tag{6} $$
Use this value throughout each high arc; make $U$ linear in angle between adjacent values across each low gap. Traces match. The radial high mass is exactly $M$, and the low radial mass is an additional matrix bounded by $C_\theta\eta M$ by the elementary integral of a linear function. The angular energy is exactly $\eta h^\top Lh$. The energy with mass $M$ and stiffness $\eta L$ is $\sqrt\eta\,z^\top Qz$ by the explicit exponential modes. Thus the full transverse energy is at most $(1+C_\theta\eta)\sqrt\eta\,z^\top Qz$. Also $|h'(\tau)|\le C_\theta\sqrt\eta\,|z|$; the common constant in $z$ may be removed. With a variable tube radius $R(t)$, $\partial_t$ multiplies the radial-log derivative by $R'/R$; integrating in radius supplies the factor $R^2 e^{-2\tau}$. Its total energy per unit length is $O_\theta(R'^2\,\eta |z|^2)$.

For two high arcs (1) reduces to one weight
$$
 z^\top Q z=
 \sqrt{\frac{\theta_1\theta_2}{\theta_1+\theta_2}
              \left(\frac1{\phi_1}+\frac1{\phi_2}\right)}\,(z_1-z_2)^2,
$$
which equals the right-angle coefficient one for $\theta_i=\phi_i=\pi/2$. Beyond two arcs, generally **all** high groups at the edge interact, not just those across one intervening gap. Indeed $A$ has nonpositive off-diagonals and its weighted cycle is connected. For any $\tau>0$, $\exp(-\tau A)$ has strictly positive entries, by expanding after adding a large diagonal shift to $-A$ to make it entrywise nonnegative. The scalar identity $\sqrt{x}=(2\sqrt\pi)^{-1}\int_0^\infty(1-e^{-\tau x})\,d\tau/\tau^{3/2}$ gives via the spectral theorem that $A^{1/2}$ has strictly negative off-diagonal entries. Hence $Q$ is the Laplacian of a complete weighted graph on the high groups, with weights $-Q_{ij}$. In the equal-angle four-terminal case the first row of $Q$ is
$$ \left((1+\sqrt2)/2,\ -1/2,\ (1-\sqrt2)/2,\ -1/2\right), $$
so even the opposite terminals have a nonzero coupling $(\sqrt2-1)/2$.


## 3. Embed the upper fields in the whole three-dimensional cell

A fixed small $\kappa>0$ makes tubes of radius $R_j(t)=\kappa\min(t,\ell_j-t)$ disjoint and contained in the stated sector geometry for every active edge. To see this, away from endpoints each edge segment has a positive minimum distance to all nonincident geometric pieces. At an endpoint, the distinct outgoing edge rays have positive angular separation, and all nearby cells are polyhedral cones. For a nonincident face piece in the vertex cone, use its actual closed conical sector, not the entire plane extending it. The outgoing edge direction outside that sector has positive distance to it at unit distance from the vertex. Homogeneity gives a distance at least a positive constant times the distance along the edge to the endpoint. Decreasing $\kappa$ handles the finitely many constraints, including wrap. Choose small disjoint fixed balls about the vertices, small enough that the tessellation is exactly conical in each and each incident tube is a straight cone there.

Choose a minimizing assignment in (2). Use (6) throughout each tube; its wall data are constant on high arcs and linear in angle through low gaps. Outside the tubes the high part is assigned its component value. To fill the low region, prescribed values must be extended without paying high energy at an isolated point. Here are the details.

**In each vertex ball.** On its sphere remove the open caps occupied by the cones. Prescribe the high values on the retained closed high spherical pieces and the tube wall data on the cap boundary circles. These are compatible: high portions touching outside caps come from a shared face or an inactive edge, so have the same value. Distinct closed high portions assigned different values are separated. A cap boundary meets an incident interface plane along rays at a fixed angle (the interface contains the cap axis), and the interpolating angular function equals the required constant on each of its high sectors. Thus the data are Lipschitz on the union: pairs of disjoint compact pieces have positive separation, and across an incident arc the distance to the high sector bounds angular departure from its constant segment up to a fixed factor. The angles and cap radii are fixed. Extend this real-valued function on the sphere by the infimum-of-cones Lipschitz formula, and carry it radially inward outside the caps. The gradient there is $O(1/|x-v|)$ and zero on the high parts. Its square is integrable in three dimensions. This step does not apply that reasoning blindly to two-dimensional vertices.

**Away from vertex balls.** On the compact remaining torus prescribe the high values, the values on tube walls, and the just-filled exterior sphere traces. Ordinary Lipschitz extension now suffices, applied to the affine-periodic correction after subtracting $e\cdot x$. Each tube radius in this exterior is bounded away from zero, and the angular circle data are Lipschitz. High–tube junctions are as above. For a tube wall meeting a sphere, the wall is conical there: project a wall point radially onto that sphere. This preserves the wall data and moves it by at most its distance to the other sphere point in a cross-set comparison. The same projection works at a high-piece/sphere junction. Other disjoint closed pieces have positive separation. These local bounds and compactness give Lipschitz data on their union. Extending the correction periodically on the torus and adding $e\cdot x$ gives the desired field. It has matching traces at the spheres and the tube walls; at an edge axis the positive powers in (6) have finite energy, and boundedness eliminates any additional distributional derivative on the deleted axes and vertices.

The exterior only pays low energy $O_e(\eta)$. The exact-length tube energies and axial charge from §2 therefore give the upper bound in (3), with error $O_e(\eta)$. If the minimum $G(e)=0$, all assigned values at each active edge coincide, so its tube trial can be constant. In that case the constructed field in fact has zero gradient a.e. on the original high phase.

## 4. Lower convergence and topology

Let $E_H=\int_{\rm high}|\nabla U|^2$ on one period of a smooth affine-periodic minimizing trial. A low energy within $O(\eta)$ of the infimum exists by density. Given the upper bound above, $E_H\le C_e\sqrt\eta$. Use a fixed average on each lifted high cell. Across two high face neighbours their means differ by at most a fixed multiple of the square root of their combined gradient energies: apply Poincaré on each convex cell and a trace on a central patch of the common positive-area face. Select a spanning forest on the quotient and lift it. Assign each face component the mean at its root, using affine jumps in returning to base representatives. The remaining high-face constraints are satisfied exactly because $e$ pairs to zero with their winding displacements. The square errors between the high cell averages and the assigned values are bounded by $C E_H$, by finite paths and Cauchy–Schwarz.

Choose $\delta>0$ less than one quarter of every active edge length. Restrict to $t\in[\delta,\ell_j-\delta]$ and use a cylinder of radius $R_\delta=c\delta$ along this middle segment, choosing $c$ small enough that the double-radius annular trace region fits the original sectors. Cylinders are disjoint. On their outer arcs the high mean $h_i(t)$ differs from the assigned face-component value $z_i$ by a function with total squared integral bounded by $C\delta^{-2} E_H$. To verify this, on each incident high sector use the one-dimensional radial trace estimate between $R_\delta$ and $2R_\delta$: the squared trace error is bounded by a radial-energy term plus $C/R_\delta^2$ times the volume squared error from that cell's mean. The latter is bounded by the fixed convex-cell Poincaré inequality. Average the sector means and add the face-forest errors. The constant may depend on the fixed tiling, but not on $\delta$; the only singular factor is $R_\delta^{-2}$.

Use (5) on each retained segment. In the norm induced by $Q_j$ on the union of segments, its actual vector of arc means has distance at most $C\delta^{-1}\eta^{1/4}$ from the assigned constant vector. The norm of that constant vector is at least $\sqrt{V(1-2\delta/\ell_{\min})G(e)}$, because the full edge sum is at least (2). Thus, up to the $O(\eta)$ excess of the trial,
$$
 \frac{k_\eta(e)}{\sqrt\eta}\ \ge\
 \frac{1}{V\sqrt{1+C_\theta\eta}}
 \left(\sqrt{V(1-2\delta/\ell_{\min})G(e)}
          -C\delta^{-1}\eta^{1/4}\right)_+^2 - O(\sqrt\eta). \tag{7}
$$
The constants absorb the finitely many $Q_j$ norm bounds. Setting $\delta$ proportional to $\eta^{1/8}$ gives (3). If there are no active edges, the lower leading coefficient is zero without taking any minimum length. This proof does not require a uniform numerical regularity theorem at an insulating polyhedral edge.

If a face winding contributes, the same face-average estimate along a lifted winding path gives a positive lower bound on the high-phase energy: the voltage jump is fixed and nonzero. The limit exists by monotonicity in $\eta$. If $G(e)=0$ and $e\ne0$, the $O(\eta)$ upper bound and $k_\eta(e)\ge\eta|e|^2$ give the third scale. Moreover $k_\eta(e)/\eta$ increases as $\eta$ decreases. By weak compactness under a mean normalization, its limit is the low-phase Dirichlet minimum over affine-periodic $H^1$ functions with gradient zero a.e. on the high phase, as in the cubic proof.

The geometric mechanism therefore generalizes, but the correct local weight depends on all the angular sectors. A high network connected only by isolated vertices does not generate this edge term. At an edge a fixed number of terminals or a graph built only from angular nearest neighbours may miss a positive fraction even in the limiting coefficient.

**Context and limits.** [Berlyand and Golden (1994)](https://doi.org/10.1103/PhysRevB.50.2114) treat planar checkerboard corner effects, and [Borcea and Papanicolaou](https://doi.org/10.1137/S0036139996301891) derive network descriptions for high-contrast transport. Fractional graph Laplacians and their nonlocal edges are established, for example [Riascos and Mateos (2014)](https://doi.org/10.1103/PhysRevE.90.032809); here the square root arises as a local half-line boundary energy in angular variables. The statement concerns fixed periodic convex cell partitions, not random densely packed spheres or a simultaneous limit in which dihedral angles, cell sizes or contact lengths collapse.


## 5. A prism test in which omitting opposite terminals is wrong

In the planar unit square grid split every square by its **even-parity diagonal** (the two endpoints have even coordinate sum). Each right triangle has an odd-parity right-angle vertex; let $(s_x,s_y)$ be the signs of the quadrant of the square as seen from that vertex. Give the triangle sign $s_xs_y(-1)^{x_{\rm odd}}$. Neighbouring triangles across a square side have opposite quadrant signs at their shared odd right-angle vertex. Across an even diagonal the two odd vertices differ by one in their $x$ coordinate and their quadrant sign products agree. Thus both types of planar interfaces have opposite labels. Extend each triangle to a right prism of unit height in layer $k$ and multiply the sign by $(-1)^k$. The result is period 2 in three dimensions, has no high face neighbours, and is **not** an extrusion of a fixed planar indicator.

At each even planar vertex, a vertical edge has eight equal 45° sectors alternating in phase. The four high groups therefore get both adjacent weight $1/2$ and opposite weight $(\sqrt2-1)/2$. At an odd planar vertex the vertical edge gets the two-group weight one. At horizontal edges the four incident right-prism sectors are right angles and alternate, giving one link with weight its length (one or $\sqrt2$). Enumerating the quotient edges gives 16 adjacent and 8 opposite four-terminal links, 4 two-terminal vertical links and 24 horizontal contacts.

The reduced graph tensor in the three coordinate axes is exact:
$$
 G(e)= e^\top\operatorname{diag}(3-\sqrt2,\ 3-\sqrt2,\ 2+\sqrt2)\,e .
$$
For example, the $z$ coefficient can be seen without matrix inversion: assign each prism the value of its middle height. Currents through the same three horizontal contacts above and below cancel nodewise; the vertical contacts carry no difference. Per unit volume the horizontal lengths sum to $2+\sqrt2$. The other components and zero cross-terms follow by exact solution of the eight-node periodic graph. If the opposite couplings are removed from the local matrices, the in-plane coefficient instead becomes $-1/4+9\sqrt2/8$; this misses more than 15% of the correct leading coefficient. This is a counterexample to replacing the local matrix by only its cyclic nearest-neighbour weights, not a counterexample to a separately recalibrated approximate graph.

Reproduce with `python3 -B multiterminal.py` (Python and SymPy; tested with 1.14). The graph is constructed from the periodic prism incidences. The solver uses exact arithmetic in $\mathbb Q(\sqrt2)$, checks stationarity and all coordinate/cross-component values, and verifies the example with opposite links omitted. It does not discretize the continuum PDE.

## 6. Stable angles versus unstable contact type

For a fixed incidence and affine winding scheme, suppose every $\theta_i$ and $\phi_i$ of an edge changes by relative amount at most $\delta<1$. Then
$$
 (1-\delta)M\ \preceq M'\ \preceq(1+\delta)M,\qquad
 (1+\delta)^{-1}L\ \preceq L'\ \preceq(1-\delta)^{-1}L.
$$
The half-line minimum for mass $aM$ and stiffness $bL$ scales by $\sqrt{ab}$ (rescale the half-line variable). Its monotonicity in each quadratic energy thus compares the local matrices as
$$
 \sqrt{\frac{1-\delta}{1+\delta}}\,Q
 \ \preceq Q'\ \preceq
 \sqrt{\frac{1+\delta}{1-\delta}}\,Q.
$$
If edge lengths additionally change by at most the relative amount $\delta_\ell<1$, multiply the left and right factors by $1-\delta_\ell$ and $1+\delta_\ell$, respectively. Summing contributions and minimizing over the same affine assignments gives the identical comparison for $G(e)$. This assumes the period translations relevant to $e$ do not change, or that their affine jumps are held fixed; it is **not** a claim that changing incidence or introducing a finite gap has a small effect. Compare the qualitatively different gap/bridge limits in [the rounded-edge note](rounding.md).
