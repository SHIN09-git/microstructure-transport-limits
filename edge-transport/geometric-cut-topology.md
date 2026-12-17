# A finite three-dimensional pair with exactly matched geometric cut areas

Research draft, not peer reviewed. A continuum construction different from the matched voxel-cut examples. The two scalar two-phase periodic media have exact half-volume, ambient-identical actual phase topology, and in **each phase and each coordinate direction the same minimum geometric winding cut area**. At contrast \(10^6\), their directional x conductivity ratio exceeds **12.57**, and \(D_8<8.4\times10^{-5}\). The statistic is an upper bound, not exact equality; conductivity separation is only asserted in x. The definitions admit thin connectors and no fabrication or experimental conclusion follows.

## 1. Meaning of geometric cut

Work on the cubic unit flat torus with product metric and Euclidean-normalized two-dimensional Hausdorff measure \(\mathcal H^2\). For one open phase \(P\) and one axis i, a cut is a Borel subset of \(P\) that meets **every** closed continuous curve in \(P\) with nonzero i coordinate winding, including oblique or multiple windings. Its area is \(\mathcal H^2\) of the set, and the minimum is the infimum over cuts. One can require countable 2-rectifiability instead: the lower proof below applies even without this requirement and the minimizing candidates are planar sets. This is a geometric area definition, not count of severed digital edges and not electrical resistance.

Two elementary principles prove the minimum exactly in this construction. First, projecting a cut to the transverse two-torus is 1-Lipschitz. If the phase contains full axial circles for a measurable set of transverse coordinates \(Q\), then every cut intersects each such circle and projects onto a superset of Q. Consequently its Hausdorff area is at least the area of Q. Second, the intersection of the phase with any coordinate cross-section is a cut, since a nonzero winding curve has surjective i projection. We arrange that a chosen cross-section has exactly the above lower area for each phase and axis.

## 2. Geometry, phase volume, and topology

Use centered coordinates in \([-1/2,1/2]^3\) with periodic identifications. Set
\[
     b=1/400,\quad r=1/100000,\quad
     Q_w=\{(y,z): |y|,|z|<b,\ \min(|y|,|z|)<w\},
       \qquad q=|Q_r|=8br-4r^2 .
\]
The plus-shaped \(Q_w\) contains \(Q_r\) for \(w\ge r\), and every such section has the same coordinate projections \((-b,b)\), achieved along its two central coordinate lines. The square at \(w=b\) has area \(4b^2\).

Take the closed high core cube \([-s,s]^3\) with gap length \(g=1-2s\). In each axis attach a single tube through the exterior gap and periodic seam between the two opposite core faces, around the corresponding coordinate axis. These three tubes outside the cube are disjoint, since their two transverse coordinates have magnitude at most b while the axial one has magnitude at least s. In B all three tubes have cross-section \(Q_r\) throughout. Choose \(s\) so
\[
                      (2s)^3+3gq=1/2 .
\]
For these parameters the left side strictly increases on \(2s\in[0.79,0.80]\), takes values below and above half at the two ends, and yields \(0.20<g<0.21\). Use material interiors of the resulting closed solid; at attachments take the interior of the closed union, so the matching faces do not create artificial phase boundaries.

In A change the x tube alone: with t the signed axial distance from its periodic seam in \([-g/2,g/2]\), use \(Q_{w(t)}\) for
\[
        w(t)=\min\{b,\ r+\operatorname{dist}(t,\{-g/2,\,0,\,g/2\})\}.
\]
Thus the cross-section is exactly \(Q_r\) at both attachments and the seam, and opens at unit radial log-free slope into the four intervening flare pieces. All four reach b since \(g/4>b-r\). Let \(\Delta=\int (|Q_{w(t)}|-q)\,dt\), with \(0<\Delta<4b^2 g\). Remove from the A core its small positive-corner cap \(x+y+z>3s-d\) with \(d=(6\Delta)^{1/3}\), of exact volume \(\Delta\). All coordinates of this cap exceed \(s-d\), with \(d<1/30\) by the parameter bounds. It does not intersect any central coordinate plane, any of the connector attachments, or the current paths used below. It is open to the exterior (not an isolated low cavity). Both high volumes are now exactly \(1/2\).

The overall solid is a cube-like chamber with three regular one-handles, each the respective tube through a periodic gap, attached along a pair of disjoint disks. The plus cross-sections are star-shaped closed topological disks, and their radial boundary lengths depend continuously and positively on angle and t. The changed x tube is carried to/from the original one by an increasing radial map on each transverse ray sending its plus boundary to the other plus boundary, fixing the outer radial boundary of a slightly larger square \([-2b,2b]^2\). This transverse map is identity at both attachment planes; it glues to identity elsewhere. The corner clipping is a separate ambient homeomorphism: on rays from the core's center that reach the clipped corner, radially shift the old core radius to the clipped radius, extend increasingly to identity at a larger radius in the same small corner neighborhood, and keep all other rays unchanged. This may be done within a shell whose coordinates at the corner are strictly away from all attachment patches and all period faces: for the affected directions the original cube boundary has all three coordinates \(>s-d\), the old and new radial positions differ by \(O(d)\), and the outer end can stop where the largest coordinate is \(s+\delta<1/2\) with fixed \(\delta>0\). Take a smaller inner radius before the clipped radial value and map piecewise linearly between the matched anchors. As the clipped depth in a direction tends to zero the radial displacement tends uniformly to zero; the map and inverse therefore glue continuously to the unaffected directions. Both constructions lift periodically and commute with all period translations.

Both high interiors are connected and wind in all three directions along their axial tubes. Their low exteriors are connected: the compact embedded high handlebody has one connected locally collared boundary (start with a three-ball and attach the three products of disk and interval along disjoint boundary disks); every component of the exterior meets this boundary, and by the collar its exterior component is locally constant along the connected boundary. The same topology follows directly for A by the ambient map. Explicit low winding circles in every axis also follow from the low cut description below; for instance the three circles through a point of positive coordinates all strictly above s and not near the transverse tubes are in one low component. The two physical phase partitions are thus ambient-homeomorphic, not merely graph-connected.

## 3. Exact minimum area in both phases and all axes

For a high cut in direction i, the straight periodic axial circles at every transverse point in \(Q_r\) are high throughout: the ith connector sections all contain \(Q_r\), the core contains it at every axial coordinate not in the connector, and the A corner clip is far away. The seam section in direction i has high area exactly q in both materials. No other tube intersects that seam because the other tube axes have transverse magnitude at most b there, whereas the seam coordinate has magnitude \(1/2\). Thus the projection lower bound and seam cut agree, yielding **high minimum area \(q\)** for all three axes in both materials.

For a low cut in x, its full family of straight low circles outside the transverse projection of the closed high solid gives lower area \(1-|\pi_{yz}(\mathrm{high})|\). The projection is exactly the high slice at \(x=0\), up to null boundary edges: the core projects onto its full square realized at this slice; the x connector projects inside that square; each of the y,z connectors achieves its yz projection at \(x=0\) because a plus cross-section contains its two central lines. The corner clip changes no central slice and cannot remove any projection already realized on that slice. For a low cut in y, use the analogous projection into xz; crucially even the widened A x connector has the same xz projection as B, since at every x its central \(y=0\) line attains all \(|z|<b\). For a low cut in z the analogous fact uses its central \(z=0\) line attaining all \(|y|<b\). Thus in every axis the projected high region equals the high cross-section in the corresponding central plane and consists of a \((2s)\)-square plus two disjoint connector strips of length g and width \(2b\) outside that square. Its area is \(4s^2+4bg\) in both materials. The low intersection with the central plane is a valid cut with exactly the lower area. Hence **low minimum area \(1-4s^2-4bg\)** in all three axes of both. These arguments do not restrict possible competitors to flat surfaces or assume that a numerical mincut returns the geometric infimum.

## 4. Conductivity and statistics at the specified contrast

Put the reference scalar conductivity 1 in high material and \(\eta=10^{-6}\) in low. In B take the x potential constant in the central interval \([-s,s]\) and increasing at gradient \(1/g\) through the entire axial gap. Its affine increment is one, and its only nonzero gradient occurs in a region with high cross-sectional area q (the other two connectors cannot reach these axial coordinates). Therefore
\[
                 k_B(e_x)\le\frac{q+(1-q)\eta}{g}<6\times10^{-6}.
\]

In A pass a unit-flux rectangular current through the changed x connector, with half-widths \(w_y=b,\ w_z=w(t)\). In the chamber next to each attachment, keep \(w_y=b\) and increase \(w_z\) linearly from r to b. Then increase both half-widths together from b to \(B=1/20\) at unit slope; deeper in the core keep both fixed at B. There is room for these flares on both cube sides since \(s>.395\). The support is high throughout, disjoint from the positive-corner clip. In each rectangle use
\[
 J=\frac{(1,w_y' y/w_y,\,w_z'z/w_z)}{4w_yw_z},
\]
and zero elsewhere. Its flux across every x-plane is one, transverse means vanish by reflection, and it is weakly divergence-free by the usual cancellation of axial density change with transverse expansion, tangency to the four sloping sides, and matching normal flux at width breakpoints. It is periodic across the seam. Its reciprocal energy, here just its square norm since the support is high, is
\[
 R=\int \frac{1+\{(w_y')^2+(w_z')^2\}/3}{4w_yw_z}\,dx .
\]
In the gap, the constant portions cost at most \(g/(4b^2)\) and the four one-width flares cost \(4\log(b/r)/(3b)\). Two more one-width flares in the chamber cost \(2\log(b/r)/(3b)\); the two square flares total at most \(5/(6b)\), and the wide core portion at most \(1/(4B^2)\). Thus using \(g<0.21\), \(\log 250<5.53\),
\[
 R< R_+=\frac{0.21}{4b^2}+\frac{2(5.53)}b+\frac{5}{6b}
                  +\frac1{4B^2}=13257\frac13 .
\]
The fixed mean-x periodic current inequality gives \(k_A(e_x)\ge1/R\). These explicit rational bounds give \(k_A(e_x)/k_B(e_x)>12.57\), in the normalized continuum PDE, not a resistor-network surrogate. No ratio in y or z is claimed.

The high supports differ only in the added x gap material and removed corner cap, of total measure  \(2\Delta<8b^2g\). For any real sample offsets use the same-origin coupling: a word differs only if one of its sample positions falls in this symmetric difference. For eight points,
\[
               D_8\le 8(2\Delta)<64b^2g<8.4\times10^{-5}.
\]
This is an upper bound, not a verified maximizing witness or a manufacturing robustness guarantee. Since \(q\) is small and the construction allows very thin cross arms, a minimum achievable feature size or free-form tolerance constraint would be a different problem.

Run `python3 -B geometric_cut_check.py`. It verifies chamber bracket, cut areas' expressions, cap capacity/clipping regime, analytic current bound ingredients (including a rational exponential series witness for the logarithm) and the strict finite comparison. The projection and ambient-topology arguments are analytic, not a mesh cut computation.
