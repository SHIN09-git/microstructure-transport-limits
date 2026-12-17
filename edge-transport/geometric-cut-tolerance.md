# Geometric true-cut counterexamples survive a continuous independent connector envelope

Research draft, not peer reviewed. A precise mathematical shape-tolerance statement for [the cubic true-area cut pair](cubic-geometric-cut.md). It gives an explicit **simultaneous** result: all real-offset eight-point word laws differ by less than \(10^{-4}\) in total variation; both actual open phases are connected, wind in all three directions, and have identical ambient topology; all six true winding cut areas match; high fraction is exactly half; and at contrast \(10^6\) the ratio is **\(>53.96\) in every direction** throughout a specified independent shape class. The radius is allowed to be very small. This is not a production tolerance, a statement about unprotected seam shapes, or an experimental measurement.

## 1. Independent continuous shape class and exact common quantities

Use the unit torus geometry and parameters of the cubic cut example:
\[
 g=9/2000,\quad s=(1-g)/2,\quad b=1/10,\quad r=1/8000000,\quad
 Q_w=\{|y|,|z|<b,\ \min(|y|,|z|)<w\}.
\]
On each axial exterior gap write \(t\in[-g/2,g/2]\) and \(d(t)=\operatorname{dist}(t,\{-g/2,0,g/2\})\). Independently at every axis and separately for A and B, choose any continuous positive star-shaped sectional radial function about the transverse origin, subject to the following inclusions at every t:
\[
 \begin{array}{ll}
 Q_{r+(4/5)d(t)}\ \subset\ Q^A_t\ \subset\ Q_{r+d(t)},\\
 Q_r\ \subset\ Q^B_t\ \subset\ Q_{r+(1/5)\min\{r,d(t)\}} .
 \end{array}
\]
Use closed solids or open interiors consistently at material interfaces (measure-zero distinctions do not change statistics or energies). These are angularly nonuniform shape allowances: A may lose up to one fifth of its nominal radial flare rise in the plus descriptor, and B may swell beyond its old radius by up to one fifth of r away from protected sections. They are not a claim of freely shifting the connector centers. At all gap attachments and seams (where \(d(t)=0\)), both sections are exactly \(Q_r\). They always contain its two central lines and the entire plus cross-section. No derivative bound or angular symmetry of the chosen sections is required.

In each sample start with the same core cube and balance total volume exactly by clipping all eight cubical corners by the same depth within that sample, computed from its total connector volume. These depths can differ between samples. Both depths lie within the two deterministic extreme values of the prior example, because \(Q_r\) is contained everywhere and the largest possible connectors are the earlier cubic wide versions. Thus the clearance from coordinate central planes, the projection arguments and the collar attachments persist; in particular \(s-d_{\rm notch}>103/1000>b\). Since every sectional radius is positive, continuous and fixed at both axial endpoints, the radial circle map between any two such sections, fixed on a common large transverse boundary, gives an ambient periodic homeomorphism, together with the same core-chamber radial clipping map as in the cubic example. Connectedness, low exterior collar and all three unit winding classes of both phases remain as before.

The true geometric cuts use the same definition (any Borel phase set intersecting every loop of nonzero winding in the specified axis; area is Hausdorff \(\mathcal H^2\)). The full axial circles of transverse section \(Q_r\) and the seam cut now give in both media the exact high area \(q=8br-4r^2\) in each coordinate. For low, projection of high equals its central slice in every transverse plane: the clipped core keeps the full central squares; the parallel connector projects inside a core square; each orthogonal one attains the full strip at its coordinate zero because \(Q_r\) already contains the two central lines and no allowed section protrudes outside the fixed square. The low circles outside this projection and the low central slice give the same exact low area \(1-4s^2-4bg\) in all six comparisons. This addresses geometric cut area, not weighted resistance across that surface.

Every A section contains the B section at the same t (positive nesting by the factors \(4/5,1/5\)). Consequently the shell-volume difference is the sum of the three exterior connector volume differences; the A chamber is clipped deeper by exactly that sum to restore volume. The symmetric difference of the actual high phases is at most \(6\Delta\), with the same \(\Delta=(b-r)g^2-g^3/12\) as in the cubic nominal pair. Coupling any word by the same origin gives \(D_8\le48\Delta=9.68353785\times10^{-5}\), no maximizing claim. Channel perturbations were independent; only the total phase-volume balances are imposed samplewise by the chamber clipping. Both phase-connectivity classes and all true area cuts are fixed throughout.

## 2. Uniform finite transport from symmetric comparison masks

Although arbitrary chosen profiles can be anisotropic, take the scalar lower comparison for A with all three sections exactly \(Q_{r+(4/5)d(t)}\) and the **most deeply clipped** permitted core. It is contained in every chosen A, and it is cubic symmetric. For B compare upward to the cubic symmetric mask with the **least deeply clipped** permitted core (the earlier nominal B depth) and all connectors of constant cross-section \(Q_{(6/5)r}\). It contains every chosen B: extra B connector volume can only deepen the exactly balancing notches. This envelope need not itself obey the exact half volume or protected seam area. Monotonicity of the continuum cell energies makes these valid comparison masks; scalarity is used on them only. Thus the resulting bound is identical in every direction without assuming cubic symmetry of the independently rough pair.

Apply the three disjoint rectangular currents of the preceding cubic proof with \(z_0=1/40\) and the same chamber flare slope \(\nu=7/4\). They fit these comparison cores. With the minimal gap flare slope \(m=4/5\), replace the common axial gap resistance term by
\[
       \widehat G = (m^{-1}+m/3)b^{-1}\log\!\left(1+\frac{mg}{4r}\right).
\]
This integrates all four rectilinear one-width flares; the two chamber flare bounds and constant chamber terms are unchanged. Thus with \(C_*=(\nu^{-1}+\nu/3)/(2b)\),
\[
 R_1\le \widehat G+C_*\log(z_0/r)+(4bz_0)^{-1},\qquad
 R_2\le \frac{2b}{b-z_0}\bigl(\widehat G+C_*\log(b/r)+(4b^2)^{-1}\bigr).
\]
Their disjointness and divergence-free mean-current certificate are unchanged because their profiles were explicitly built in the lower comparison mask, not in the uncertain A shapes. The simple gap-only weak voltage bound already gives \(>25.81\) from these currents. A sharper potential exploits the low corner pockets required for exact volume balance.

Let \(a_0=g/2\), \(m_0=21/200\), \(W=1/2-m_0=79/200\), and \(k_*=(W-a_0)/W\). (Here \(k_*\) is a slope, not a conductivity.) Let t be signed x distance to the seam and prescribe
\[
  U(t,y,z)=\tfrac12\operatorname{clip}(t/a(y,z),-1,1),
 \quad a(y,z)=a_0+k_*\bigl(\min(|y|,|z|)-m_0\bigr)_+ ,
\]
with the usual affine increment across one lifted axial period. For the least clipped B core, \(s-d_B<m_0\), verified by cubing the exact baseline depth relation; also \(m_0>b\). When \(\min(|y|,|z|)\le m_0\) the nonzero-gradient band has \(|x|>s\), so its only high material is the x connector. When \(\min(|y|,|z|)>m_0\), the band satisfies \(|x|>1/2-a\ge m_0\). In that band any point in the core box would have all three absolute coordinates above \(s-d_B\) and is clipped; the x connector cannot reach those transverse positions, and the y,z connectors cannot reach this x coordinate because \(|x|>m_0>b\). Thus even in the enlarged B comparison geometry this part of the widened voltage window is entirely low. In its high x connector the half-width a is constant \(a_0\); there its weighted unit high energy is exactly \(q_{\rm up}/g\), with \(q_{\rm up}=8b(6r/5)-4(6r/5)^2\). These support statements rule out paying high conductivity for the broadened corner window.

The unweighted energy \(\beta=\int|\nabla U|^2\) equals \(\int (1+|\nabla a|^2/3)/(2a)\,dy\,dz\), obtained by integrating t on \([-a,a]\). The central transverse region has area \(1-4W^2\). In the four corner squares, \(w=\min(|y|,|z|)-m_0\) has unnormalized density \(8(W-w)\) on \(0<w<W\), and \(|\nabla a|=k_*\) there almost everywhere. Thus
\[
 \beta=\frac{1-4W^2}{2a_0}
   +4(1+k_*^2/3)
       \left[\left(\frac W{k_*}+\frac{a_0}{k_*^2}\right)
                    \log(W/a_0)-\frac W{k_*}\right] .
\]
Use the rational upper \(\log(1580/9)<5.168\), obtaining \(\beta<92.402\). Consequently the B directional energy bound is \(B_{\rm up}=\eta\beta_+ +(1-\eta)q_{\rm up}/g\). At \(\eta=10^{-6}\) the upper logs \(8.883,12.207,13.593\) in the inherited A currents yield the rational comparison \((R_1^{-1}+R_2^{-1}+R_2^{-1})/B_{\rm up}>53.96\), uniform over the whole allowed shape class. The same voltage applied to the unperturbed cubic pair, with q instead of \(q_{\rm up}\), and its previously cited three currents improves its lower ratio to \(>58.98\), without changing any geometric part of that pair. These are exact one-sided finite guarantees, not typical-case estimates. No outside-gap shape errors, neck removal, or anisotropic unknown phase parameters are contemplated.

The checker verifies the rational energy constants, allowed-profile nesting and radius endpoint constraints used in the proof, chamber margin and exact statistic upper bound. The geometric projection, topology and conductivity statements rely on the explicit analytic certificates above.
