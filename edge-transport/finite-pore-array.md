# A finite pore-array certificate: true cut areas match, independent shape envelope, ratio above 405

Research draft, not peer reviewed. Combines a spherical-core voltage window with a finite grid of individually certified pore currents. Both are specified below. The result is fully simultaneous: both actual phases connected and winding in three axes, ambient-identical whole partition topology, exact half volume, all six true geometric winding minimum cut areas matching, full real-offset \(D_8<10^{-4}\), and **at contrast \(10^6\) an effective conductivity ratio \(>405.2\) in every direction throughout the specified independent shape envelope**. There are \(1001^2\) pores per direction and a normalized minimum plus-arm half-width \(10^{-10}\). Thus the geometry is highly idealized; this is **not** a realistic fabrication tolerance, laboratory demonstration, or a claim for arbitrary shape disturbances.

## 1. Finite physical geometry and exact volume balancing

Use unit period, a spherical core of radius \(R=493/1000\), and put \(s_0=489/1000\). There are two axial intervals in each direction: the **real voltage gap** \(|x|\ge R\) connected across the seam, of total length \(g=1-2R=7/500\), and the **common shoulders** \(s_0\le |x|\le R\) of total length \(2(R-s_0)\). Set
\[
 m=1001,\quad a=1/25,\quad \alpha=3/500,\quad \lambda=39/1000,\quad
 b=\alpha/m,\quad r=10^{-10}.
\]
The \(m^2\) pore centers in a transverse coordinate plane are the product grid of \(2aj/m\) for integer \(j=-(m-1)/2,\ldots,(m-1)/2\). At each center take the local relative transverse plus shape \(Q_w=\{|y|,|z|<b,\ \min(|y|,|z|)<w\}\). The containing b-squares are disjoint and lie within \([-a,a]^2\). Indeed \(b<a/m\). The entire shoulders' attachment arrays at \(|x|=s_0\) are inside the original spherical section since \(2a^2<R^2-s_0^2\).

In both materials use the same shoulder profiles \(w=\min(b,r+R-|x|)\), so they are at width r at \(|x|=R\) and already full-width b at \(|x|=s_0\). Only vary pore profiles **in the real gap wholly outside the sphere**. Set \(d(t)=\operatorname{dist}(t,\{-g/2,0,g/2\})\) in gap seam coordinates. Independently for every pore and axis use continuous positive star-shaped profiles within
\[
 Q_{\min(b,r+(4/5)d(t))}\subset Q^A_t
           \subset Q_{\min(b,r+d(t))},\qquad
 Q_r\subset Q^B_t\subset Q_{r+\min(r,d(t))/5}.
\]
A section is always larger in A than in B. All protected seam and actual gap-end sections equal \(Q_r\), and the common supports near the sphere are not moved or polished by this statement. The nominal cubic pair uses full \(r+d(t)\) up to b in A and constant r in B.

For each sample remove the eight spherical caps cut off by planes with outward normals (±1,±1,±1)/√3 and distance R minus cap depth from the sphere center. Choose one common depth for that sample so high volume equals exactly one half. Each cap of depth d has volume πd²(R−d/3). At d≤1/50 the angular radius is smaller than half the separation of the diagonal directions: (R−d)/R > √(2/3). Thus the caps are disjoint and do not touch the coordinate central planes. The sphere alone exceeds half; the extra full pore envelope integrates to at most \(3(1-2s_0)m^2(4b^2)=12(1-2s_0)\alpha^2\), while the volume of eight height-\(1/50\) caps exceeds this plus the sphere's excess. Thus \(0<d_{\rm cap}<1/50\), caps disjoint; they miss all central planes, attachment patches and trial currents. Pores are common in the entire shoulder overlap with the sphere, so topology mapping need not alter any tube-to-sphere junction. In the true gap each individual simply shaped star section can be changed by radial ray homeomorphisms, anchored at its containing square and both endpoints; the disjoint pore neighborhoods glue to identity in the shoulders. Adjusting the common-core cap depths by radial maps near the eight diagonals completes the ambient periodic homeomorphism. The high chamber with its \(3m^2\) regular handles is a connected compact solid with connected collared boundary, so the low exterior is connected too, as before. All the respective straight circles below demonstrate actual phase windings. Same topology is asserted within this pair/class, not across specimens with different pore numbers.

## 2. Exact true cuts and word-distance bound

For any direction along a coordinate axis, the full high axial circles through all \(m^2\) protected \(Q_r\) pore sections are retained through the shoulder overlaps and the sphere, well away from diagonal caps. The seam comprises exactly these plus sections. The projection lower bound for any Borel phase set hitting every relevant winding loop, and the matching seam cut, therefore give the true high area \(m^2(8br-4r^2)\) in every axis in both materials. No mincut multiplicity or digital edge count is used.

The low minimum area in any coordinate projection is the complement area of the high projection, attained at its central plane. The sphere's projection disk of radius R is realized by the full retained central slice. A connector in the projection axis projects entirely inside this sphere disk. An orthogonal connector family projects to the m strips at that family's transverse column positions over its common axial support \(|x_i|\ge s_0\); a central pore row exists because m is odd, and in that row the transverse plus central lines realize the same whole strips in the central plane. This holds for shoulder, gap and all chosen shape profiles by their containment of \(Q_r\) and fixed transverse bounds. Thus the high projection equals the high central plane in both masks, for all three axes, and the low area's lower bound from straight circles is attained. The exact shared low area is \(1-|D_R\cup S_1\cup S_2|\) in the corresponding two-torus, where \(D_R\) is the radius-R disk and \(S_1,S_2\) are the two orthogonal families of outer strips just described. It is positive (the union has area at most \(\pi R^2+4 m b(1-2s_0)<1\)). This is a statement about arbitrary Borel or rectifiable area cuts, not a restriction to flat candidate cuts.

All disagreements before balancing lie in the true gap extenders, where A sections contain B sections; the difference of cap volumes then equals exactly their total volume difference. Consequently normalized symmetric difference is at most \(6g m^2(4b^2)=24g\alpha^2\). The same-origin union bound for arbitrary real offsets gives \(D_8\le192g\alpha^2=0.000096768<10^{-4}\). No statistical maximizer is asserted.

## 3. Strong lower: aggregate many disjoint currents

For A use the symmetric lower mask having the lower-enveloped gap sections, common shoulders and cap depth \(1/50\). This is contained in every allowed A, hence cubic symmetry of the comparison mask suffices for every direction. In the x direction use one rectangular horizontal-arm current per pore with fixed y half-width b, z half-width \(w\) on the prescribed lower gap and shoulder profile. After entering the sphere at \(|x|=s_0\) both widths expand together to \(B=\lambda/m\) with slope 1 and remain there in the chamber. All support remains inside the sphere, since every transverse absolute coordinate is at most a and every chamber point used has \(|x|\le s_0\), so \(s_0^2+2a^2<R^2\). It misses all clipped diagonal regions since \(s_0+2a<\sqrt3(R-1/50)\). The m² pore currents for one direction are disjoint for their whole periods since \(\lambda<a\) and pore pitch is \(2a/m\). On a rectangular changing section the unit-flux vector is the usual \((1,w_y'Y/w_y,w_z' Z/w_z)/(4w_yw_z)\), tangent to side walls and divergence free, traces matching at flare breakpoints. Each has period mean \(e_x\). No equal y,z branching beyond their separated boxes is needed.

With p equal to the smallest allowed gap flare slope \(4/5\), an upper bound on the reciprocal current energy **divided by \(m^2\)** is
\[
 \mathcal R_p=
   \frac{1-2s_0}{4\alpha^2}
   +\frac{p^{-1}+p/3+2/3}{\alpha m}\log(b/r)
   +\frac{5}{6m}(1/\alpha-1/\lambda)
   +\frac1{4\lambda^2}.
\]
To obtain this, charge the wide-gap and shoulder portions through total length \(1-2s_0\); charge the four one-width gap flares and two shoulder flares separately; then the two square flares in the core, followed by a whole-period upper bound on the final wide-core length. Since all current supports are disjoint, summing Cauchy–Schwarz against any imposed periodic voltage gives \(k_A\ge m^2/R_{\rm pore}\ge1/\mathcal R_p\), not just an estimate for one pore divided by the sample volume. For the nominal pair use \(p=1\); its calibrated leading ratio is slightly larger.

## 4. Weak corner-window voltage, independent of pore count

For B enlarge to the uncut sphere and upper constant gap pore profiles with \(w=6r/5\), retaining the common shoulders. This is a cubic comparison coefficient; over its real gap axis the total high area is \(Q=m^2(8bw-4w^2)\). In the old seam coordinate t use voltage \(\frac12\operatorname{clip}(t/a_{\rm vol}(y,z),-1,1)\), with
\[
   a_0=1/2-R,\qquad
   a_{\rm vol}(y,z)=a_0+(\min(y^2+z^2,1/4)-2a^2)_+,\qquad
   A_\ast=a_0+1/4-2a^2 .
\]
In the second formula the \(a\) on the right under \(2a^2\) is the fixed pore-patch scale \(1/25\), not the voltage-width function. It stays below the sphere-free half-window because \(R-\sqrt{R^2-u}\ge u/(2R)\ge u\) for \(u\le R^2\). The y,z-directed pore families have transverse \(|x|\le a\) and the voltage band only reaches \(|x|\ge1/2-A_\ast>a\), so none of them enters the voltage energy. All x pores themselves have \(y^2+z^2<2a^2\), so in their neighborhood the half-width is \(a_0\) and the voltage varies only in the real gap, not the common shoulders. Thus exactly \(Q/(2a_0)\) of unweighted energy lies in high phase of this upper mask; importantly its dependence on pore number occurs only through Q.

By the earlier spherical integral, using \(a\) in place of b as the transverse cutoff scale,
\[
 \beta=\frac{\pi a^2}{a_0}
 +\frac{\pi}{2}\left[(1-\tfrac43(a_0-2a^2))\log(A_\ast/a_0)
                          +\tfrac43(1/4-2a^2)\right]
 +\frac{1-\pi/4}{2A_\ast}.
\]
The weak upper bound is \(\eta\beta+(1-\eta)Q/(2a_0)\). All estimates are one-sided continuum variational bounds in symmetric comparison materials, so hold for every unit direction despite independent noncubic shape choices. At fixed \(\eta=10^{-6}\) using the rational logarithm/Machin ceilings in the checker gives \(k_A/k_B>405.2\) in the independent envelope and \(>409.3\) for the nominal cubic pair. A topology match, small word-table distance and equal true separator areas do not capture the spreading resistance of these many thin parallel gates.

Run `python3 -B finite_pore_array_check.py` for the exact constants, clipping and projection bounds, \(\beta\) ceilings, and final rational ratio. It is not a finite-element calculation or a tolerance measurement.
