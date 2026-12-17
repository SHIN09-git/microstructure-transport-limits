# Fanned pore currents: robust fixed-contrast ratio above 1800 at exactly matched geometric cuts

Research draft, not peer reviewed. A separate geometric variant of [the finite pore-array pair](finite-pore-array.md), not retroactively a property of that specimen. Here the common sphere and protected shoulders let the independent microscopic pore currents spread into a macroscopic part of the large high chamber before they traverse it. This yields a stronger analytic transport bound without changing the descriptors' logic. At constituent contrast \(10^6\) the two classes have exact half-volume, ambient-homeomorphic actual partitions with open phases connected and winding in every axis, all six true winding cut areas matching, \(D_8<10^{-4}\), and the rigorous directional ratio **above 1800 for every direction and all pairs in the independent continuous envelope below**. The narrow-arm half-width is \(10^{-11}\) of the period and the model has \(1001^2\) pores per axis. This is exceptionally idealized; no engineering claim about minimum manufactured width or measured transport is made.

## Geometry, common shoulders, and preserved descriptors

Use the spherical-cap compensated chamber and symmetric arrays of the preceding finite pore note, with these rational parameters:
\[
    R=249/500,\quad s_0=989/2000,\quad g=1-2R=1/250,\quad
    m=1001,\ a=1/25,\ \alpha=11/1000,\ b=\alpha/m,\ r=10^{-11}.
\]
Thus the common shoulders have total axial length \(g_s=2(R-s_0)=7/1000\), and the real exterior gap has length g. In the gap at every axis and pore use the same independent profile envelopes as there:
A bounded between plus sections with widths \(\min(b,r+(4/5)d(t))\) and \(\min(b,r+d(t))\); B bounded between plus sections \(Q_r\) and \(Q_{r+\min(r,d(t))/5}\); \(d(t)\) is distance to the two actual gap endpoints and the seam. All sections positive continuous star shapes; the prescribed min profile is shared. Protected actual gap-end and seam sections equal \(Q_r\).

Change only the common shoulders relative to the previous narrower cap. Set \(\zeta=39/40\), \(\beta_0=\zeta a\). Moving inward from \(|x|=R\), first grow the plus section of cap b from r to relative arm radius b at slope one. Then grow the resulting square at slope one in both transverse directions from b to \(\beta_0/m\); remain at that width until \(|x|=s_0\). The shoulder is long enough for both flares and ends in the sphere, since the entire center-array transverse patch \([-a,a]^2\) lies inside the core's spherical section at \(s_0\) (\(2a^2<R^2-s_0^2\)). This geometry is fixed and identical in all pair specimens. No physical radial fan outside the sphere is needed; the fan described later is only a current path **inside the already high chamber**.

Remove eight equal diagonal spherical caps samplewise so volume is exactly one-half. A cap height \(1/20\) suffices as maximum; the rational checker verifies the sphere alone exceeds half, and the eight disjoint caps at that height remove more than all possible excess volume (entire external porosity is at most \(12(1-2s_0)\beta_0^2\)). Their angle is still too small to meet central coordinate planes. The protected attachments are outside cap neighborhoods. Nested A versus B changes occur only in true gaps; the compensating cap difference is exactly their added volume. The radial periodic ambient maps in each pore, fixing both true gap endpoints and the bounding local square, then the cap radial deformation at the diagonal corners, act exactly as in the [previous proof](finite-pore-array.md). The open high phase is one chamber with \(3m^2\) attached handles; its outside is likewise connected by the connected collared boundary argument. All phase windings below are actual, not nominal voxel paths.

Each high direction has \(m^2\) protected full axial circles in its plus sections \(Q_r\), and its seam gives precisely that section collection; hence actual geometric area \(m^2(8br-4r^2)\) matches in each axis by the projection proof for **all Borel winding separators**. For low in every axis, the relevant high projection exactly equals the central plane slice, because the central pore row exists and realizes all transverse strips for each perpendicular connector family. In the common widened shoulders those widths have their specified shoulder-dependent square/plus cap (not just b), again realized by the central row identically in both specimens. The connector family parallel to the projection axis is inside the same central sphere disk projection. No diagonal clipped corner changes that central slice. Therefore the exact low cut areas, given by one minus these common projection areas, agree in each axis. This addresses actual minimal separator area, not digital winding cuts. Substantial low axial circles are present since \(\pi R^2+4\beta_0(1-2s_0)<1\) bounds the whole high projection area above it.

By coupled origins the only differing material volume lies in the three real gaps and the compensating cap volumes: their symmetric difference is at most \(24g\alpha^2\). Thus \(D_8\le192g\alpha^2=0.000092928<10^{-4}\), at arbitrary real offsets. No equality of full laws is claimed.

## Fanned conserved flows in the high comparator

In A use the cubic lower mask with the lower-enveloped gap profiles and caps of height \(1/20\). It is contained in every A despite possible independent angular asymmetry. For direction x assign unit flux to each of the \(m^2\) separated pores. Its gap support is a rectangular arm of y half-width b and the indicated varying z width; in either common shoulder the support follows the identical one-width flare then the square expansion of that pore. These pieces fit exactly, and the old rectangular-current resistance formulas apply.

In the core set \(x_1=s_0-(a_1-a)/v\), with \(a_1=11/50\), \(v=3/4\). Expand the array patch size as \(A(x)=a+v(s_0-|x|)\) over \(x_1\le |x|\le s_0\), then set \(A(x)=a_1\) in the innermost interval. At every section let the current's center for indices j,l be \((2A(x)j/m,2A(x)l/m)\) and its square half-width \(w(x)=\zeta A(x)/m\). Its matching chamber inlet radius is \(\beta_0/m\). Pore centers are separated by \(2A/m\), strictly more than the current box diameter \(2\zeta A/m\), for the entire fan. The full set of current supports has transverse bounds \(|y|,|z|<A(x)\). The two endpoint rational checks \(x^2+2A^2<R^2\) on each fan imply it throughout by convexity. Likewise \(|x|+2A(x)<\sqrt3(R-1/20)\) at endpoints is enough to avoid all diagonal caps there, and the constant-width core segment is safe. Thus the fan support is in high material even in the smallest comparator, with no overlaps and no necessary communication between different unit currents.

Use the flux formula with moving centers,
\[
  J_j=\frac{(1,c_y'+w'Y/w,c_z'+w'Z/w)}{4w^2}.
\]
It is tangent and divergence free by change of variables in the sectional affine box, continuous in normal flux across all width/center slope breakpoints, and has mean \(e_x\). The center paths return periodically, so integrated transverse velocities are zero. Relative to inverse area, its averaged square norm has the factor \(1+|c'|^2+2(w')^2/3\). In each fan \(|c'|^2\le2v^2\), \(w'=\zeta v/m\) up to sign. The same formula with the single moving dimension applies to the rectangular flares. Therefore the energy of one unit current divided by \(m^2\) is at most
\[
\begin{split}
 \mathcal R ={}&
 \frac{g}{4\alpha^2}+\frac{g_s}{4\beta_0^2}
 +\frac{p^{-1}+p/3+2/3}{\alpha m}\log(b/r)
 +\frac5{6m}(1/\alpha-1/\beta_0)\\
 &+\frac{1+2v^2+2\zeta^2v^2/(3m^2)}{2\zeta^2 v}
                 (1/a-1/a_1)+\frac1{4\zeta^2 a_1^2},\qquad p=4/5 .
\end{split}
\]
The terms are the wide true-gap portions, wide shoulders, four gap plus two one-width shoulder flares, two square shoulder flares, two moving core fans, and the wide core remainder bounded in length by one. The fan resistance formula follows by integrating \(1/A(x)^2\) on both linear portions; it retains the cost of moving all centers rather than dropping it. By disjointness and unit mean of each current, Cauchy–Schwarz on the separate current supports gives \(k_A\ge1/\mathcal R\). Symmetry of the cubic comparison mask, not necessarily of the perturbed specimens, makes this a directional bound.

## Weak upper and strict finite ratio

The large comparison mask for B uses the uncut sphere and the largest permitted true-gap plus profiles \(Q_{6r/5}\), leaving the common shoulders. Use the same sphere-free voltage window as in the [unfanned pair](finite-pore-array.md): \(a_0=1/2-R\), \(A_*=a_0+1/4-2a^2\), and width \(a_0+(\min\{y^2+z^2,1/4\}-2a^2)_+\). The support stays outside the sphere, and outside the orthogonal pore arrays (these have transverse \(|x|\le a\)), and along all x pores it has width a0, so charges high material there only in the real gap, not the common shoulders. Its unweighted energy upper \(\beta\) is the same explicit annulus integral with these constants. The total high gap area of the upper comparison is \(Q=m^2(8b(6r/5)-4(6r/5)^2)\), hence \(k_B\le\eta\beta+(1-\eta)Q/g\). The upper comparison is also cubic. With \(\eta=10^{-6}\) the rational checker proves
\[
          \frac{k_A(e)}{k_B(e)}
          \ge\frac{1}{\mathcal R[\eta\beta+(1-\eta)Q/g]}
          >1800\qquad (|e|=1).
\]
This is an explicit sufficient finite mathematical construction including its compensated shape envelope, not a numerical PDE regression or claim of identical positions of every possible minimum cut. The equal chosen cuts, common projections that certify their minimum areas, and near point statistics do not measure the extent to which simultaneously active pore currents spread within the high chamber.

The reproduction script checks chamber/array clearance, disjointness limits, cap compensation, exact statistical and energy budgets and logarithm bounds using exact arithmetic. The fan Piola/current and actual area-cut arguments above are analytic.
