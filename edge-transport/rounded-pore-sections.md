# Smooth transverse gates with matched geometric cuts

Research draft, not peer reviewed. The right-angle corners in the transverse pore sections of the finite pore-array model are unnecessary. Explicit rounded star sections with smooth boundaries give the same six equalities between the true phase cut areas of the two masks, actual matching phase topology, exact half volume, D8 < 0.0001 for arbitrary real offsets, and effective conductivity ratio **strictly above 397 in every direction** at phase contrast 10^6, throughout a specified independent shape envelope. The high cut value changes when the sections are rounded; equality between materials does not. This does not assert globally smooth 3D interfaces, realistic minimum feature dimensions, unscreened manufacturing tolerance, or an experiment.

## Rounded section

Use all constants, sphere and cap constructions, pore pitch, and axial-coordinate profiles of [the finite pore-array result](finite-pore-array.md). In the local coordinates of each pore let the old transverse plus be Q_w, with bounding square half-width b and arms of half-width w (0 < w <= b). Define S_w as F_w < 1, where

    F_w(y,z) = (y/b)^200 + (z/b)^200 + 2 (yz)^200 / [w^200 (y^200 + z^200)]

with F_w(0,0)=0. The expression is smooth away from the center, homogeneous of degree 200, positive there, and satisfies (y,z)·grad F_w = 200 F_w. Therefore its boundary is smooth, compact and strictly transverse to radial rays. The open axis intervals through its center are exactly (-b,b); in particular each coordinate projection is precisely (-b,b). The sections are nested in w.

Let a=min(|y|,|z|) and c=max(|y|,|z|). Away from the center,

    a^200/2 <= (yz)^200 / (y^200 + z^200) <= a^200.

Thus S_w is inside Q_w. Conversely, for (y,z) in Q_w each of the first two terms in F_w is below 1, and its last term is below 2. Thus gamma Q_w is contained in S_w for gamma=99/100, because 4 gamma^200 < 1. All bounds include w=b; in particular there is no discontinuity at the widest part.

Use S profiles in place of Q profiles throughout: fixed shoulder, fixed S_r on all protected gap-end and seam sections, and the same envelopes with S in place of Q. Interior allowed star sections are continuous in the axial coordinate and have continuous positive radial functions, without requiring smoothness of each allowed section. The nominal S-profile constructions themselves have smooth transverse boundary at every axial position. One can also restrict the in-between choices to smooth star sections without losing the nominal witnesses or changing the bounds.

## Volume, topology, cuts and statistics

The old upper Q profile remains a common volume majorant for each chosen S profile, while the sphere is unmodified prior to cap adjustment. Therefore the same strict cap-volume bracket holds. The rounded supports are disjoint and all shoulder attachments at |x|=s0 remain wholly inside the sphere. Each radial map of gap sections can still be glued to identity outside its pore square and at the protected axial endpoints. The cuts and connectivity follow by the same elementary straight-circle method: the protected high section S_r is contained in each axial gap and shoulder section, its entire m^2 array is high through the sphere and avoids the caps, and it exactly constitutes the high seam. The high true minimum cut is therefore m^2 times the area of S_r; any Borel separator projects onto the corresponding full-circle support and orthogonal projection cannot increase two-dimensional Hausdorff measure. For low cuts, every orthogonal array's projected strips are still realized in the central section, because m is odd and each allowed shape contains the central axis intervals of S_r and lies in the b-square. The projected sphere disk is still realized in its central slice, and each projection-axis connector projects inside its disk. These identical full low-circle supports and the central sections give the same true low cuts as before.

The A lower shape contains the B upper shape by monotonicity in w, so disagreement in the gap before cap adjustment is just the nonnegative total pore-volume difference. The cap adjustment adds at most that much in symmetric difference. This leaves the unchanged same-origin coupling bound D8 <= 192 g alpha^2 = 0.000096768.

## Energy

The old A comparison current in each pore, in local transverse coordinates relative to its fixed pore center, is transported by (x,Y,Z) -> (x,gamma Y,gamma Z). Each rectangular flux support in the gap and shoulder is then contained in gamma Q_w and thus S_w. The supports inside the sphere only retreat toward their individual centers and still lie inside the old rectangular patch used to prove sphere and cap clearance. Disjointness and divergence-free unit flux are preserved. For its reciprocal energy, the x component costs gamma^-2 times its previous value, whereas the y,z components cost the same as before; this follows either by direct Jacobian calculation with the pushforward density or the rectangular width formula. The new total upper current cost is thus at most gamma^-2 times the old. The new B is bounded above by the identical old cubic weak comparison mask, because S_w lies in Q_w and the same caps can be ignored for the upper comparison. Each all-direction bound for arbitrary allowed noncubic samples follows from cubic extremal comparison masks: the fixed S-profile lower comparison for A and fixed Q-profile upper comparison for B. The new ratio lower certificate is gamma^2 times the previous strict independent-envelope certificate, hence strictly above 397.

The phase conductivities are fixed at 1 and 10^-6, period one, m=1001, and normalized protected half-width r=10^-10. Rounded cross-sections do not coarsen these dimensions. The nominal A width has a cusp at the protected seam: near it, w(t)=r+|t|. At any transverse boundary point with yz nonzero, the defining function has nonzero partial derivative in w, so the left and right axial derivatives of the radial interface disagree. This gives an actual 3D crease in that nominal construction, not merely a lack of a smoothness proof. The cap joins and sphere attachment also have not been smoothed. This result addresses the mathematical necessity of sharp transverse corners, not C-infinity smoothing of the complete interface or behavior of a fabrication process.

Reproduce exact inequalities with python3 -B rounded_pore_sections_check.py.
