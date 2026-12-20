# A quantitative rigidity rate for nearly optimal axial Stokes pores

Author-checked research note, not peer reviewed or experimentally validated. Fix 0<φ≤1/π. In the unit cubic periodic cell, let a pore Q of volume φ have no-slip Stokes axial permeability k_x, and put δ=1−k_x/(φ²/(8π)). The [exact axial shape optimum](https://github.com/SHIN09-git/microstructure-transport-limits/blob/84dbd8ad8b401734817dd4ea97a4927c237ef1f9/stokes-axis-shape-optimum/README.md) proves δ≥0 and qualitative near-equality. There is C_φ depending only on φ such that

    inf_c |Q △ (T × D_φ(c))| ≤ C_φ δ^(1/3).

Here D_φ(c) is the transverse torus disk of area φ. This holds without a reach, shape ansatz or connectivity assumption and includes the disk/band perimeter transition φ=1/π. The exponent is not claimed sharp. Straight elliptical tubes exclude any exponent larger than 1/2. The conclusion is closeness of indicators, not of boundaries, topology or local velocity gradients.

## 1. A low-perimeter quantitative disk lemma on the square torus

Let a_0>0. If a measurable E has area a∈[a_0,1/π] and perimeter P<2 then

    inf_c |E △ D_a(c)| ≤ C_(a_0) [P−2√(πa)]^(1/2).

For a smooth set with P<2, its boundary has only contractible components: one essential closed curve costs at least length one, and the total oriented homology of all boundary curves is zero. Each contractible embedded curve bounds a disk on this genus-one surface with an injective planar lift. Choosing the outermost disjoint disks gives one exterior region carrying the genus. If E includes that region, all components of E^c are bounded planar lifts, so P≥2√(π(1−a))>2, a contradiction. Otherwise all components of E are bounded planar lifts. If a_* is the area of its largest connected planar component, then P/(2√π)≥∑√a_i≥a/√a_*; in particular a−a_*≤C[P−2√(πa)], and a_* is bounded away from zero whenever the deficit is small. The [Euclidean sharp quantitative isoperimetric inequality of Fusco–Maggi–Pratelli](https://doi.org/10.4007/annals.2008.168.941) on this component gives its proximity at rate √deficit to a planar disk whose projection is injective (radius less than 1/2). Project, restore the discarded components via their area bound, then enlarge the disk to area a. If the deficit is not small, the trivial volume bound suffices. Standard smooth strict BV approximation followed by compactness of torus centers gives the finite-perimeter version; during approximation volumes can drift slightly above 1/π while the strict P<2 and the proof itself remain valid in a neighborhood.

## 2. Extract one reliable slice

For δ bounded away from zero the theorem is trivial, so consider small δ and normalize an admissible near-optimal velocity by axial flux one. Let d be the additive energy deficit from the optimal unit-flux energy 8π/φ²; choose energy so that d≤C_φ δ (take limiting optimizers for δ=0). Write u_x(x,y) for its axial component and A(x) for the true pore slice area. The earlier global supporting-line/coarea proof gives

    ∫(A(x)−φ)² dx + ∫∥∂x u_x(x,·)∥² dx ≤ C_φ d,
    ∫[∥∇_y u_x(x,·)∥²−B(A(x))] dx ≤ d.

Here B is the earlier reciprocal integrated perimeter weight. The second integrand is always nonnegative. Poincaré in x gives also the bound C_φ d on ∫∫∥u_x(x,·)−u_x(x',·)∥² dx dx'. By Markov/union bound choose a slice x_* on which the three errors |A(x_*)−φ|², section energy gap, and the average squared L²-distance to all other axial sections are jointly ≤C_φ d. Let A=A(x_*), w=u_x(x_*,·), q=|w|. The flux is one and ∫q≥1. We do not assume w≥0. The energy ∥∇q∥² is at most B(A)+C_φ d. All constants below can be chosen for A near fixed φ.

## 3. Find a nearly circular superlevel set with positive margin

Put m(t)=|{q>t}|, S_t={q>t}, p(t)=P(S_t), and let I be the square torus perimeter profile stated in the earlier proof. For nonzero m over the positive levels define

    J = ∫ m(t)^2 / p(t)^2 [−m'_ac(t)] dt,
    T(a) = ∫_0^a v² / I(v)² dv = 1/B(a).

The same Sobolev coarea/Cauchy–Schwarz proof but with actual p(t) gives 1≤(∫q)^2≤∥∇q∥² J and J≤T(A); hence 0≤T(A)−J≤C_φ d. More expressly, the pushforward of [−m'_ac(t)]dt under m(t) is dominated by Lebesgue measure on (0,A), by the monotone change-of-variables inequality. Omissions include missing initial support area, gaps at jumps and singular variation. The loss T(A)−J is the sum of (i) T'-weighted omitted measure and (ii) ∫ m²(I(m)^−2−p(t)^−2) [−m'_ac(t)]dt. Both are nonnegative. This accounting explains why flat levels or jumps do not silently remove the candidate levels.

Choose η=d^(1/3) and the interval [A−2η,A−η]. For all sufficiently small d, this is bounded away from zero, lies below 1/π even when φ=1/π (since A−φ=O(√d)), and T' is bounded above and below on it. Thus the pushforward measure of this interval is at least η−C_φ d≥η/2. Its second loss yields some finite-perimeter level t with m=m(t) in that interval and 1−[I(m)/p(t)]²≤C_φ d/η. Consequently p(t)−I(m)≤C_φ d/η. Also 2−I(m)≥c_φ η if φ=1/π, or is bounded below if φ<1/π. Therefore p(t)<2, including at the endpoint φ=1/π, and §1 gives a disk D of area m with |S_t △D|≤C_φ√(d/η).

This t is bounded below by c_φη. Indeed for the clipped field (q−t)_+, its integral is at least 1−tA and its energy is no greater than ∥∇q∥². Unless t is already bounded below by a positive constant, the slice compliance bound gives (1−t A)²≤[B(A)+C_φ d]T(m). As T(A)−T(m)≥c_φ η, the lower bound on t follows.

## 4. Transfer to all slices, and the upper limitation on any exponent

For almost every x, if a point y belongs to S_t but not Q_x, the zero extension gives u_x(x,y)=0 whereas |w(y)|>t. Thus

    ∫|S_t\Q_x| dx ≤ t^-2 ∫∥u_x(x,·)−w∥² dx ≤ C_φ d/η².

Center a disk of area φ at the center of D. Its distance in area from D is |φ−m|≤C_φ(η+√d). The missing volume of its full cylinder in Q is at most this term, the preceding transfer bound, and |S_t △D|. Equal total volumes make the symmetric difference twice the missing volume. The bound is C_φ(η+√d+√(d/η)+d/η²)≤C_φ d^(1/3), as required.

In the other direction take straight elliptical sections with semiaxes r e^t,r e^-t, r=√(φ/π) and |t| small. The explicit Dirichlet torsion parabola gives k_x=(φ²/(8π))/cosh(2t), so δ is comparable to t². The signed radial displacement of the elliptical boundary from the centered disk is r t cos(2θ)+O(t²), giving centered symmetric difference comparable to |t|. The best translation cannot improve its order: if a disk at c is nearly optimal in area distance to the centered ellipse, it is O(|t|)-close in center to zero by the disk-disk distance; by ellipse reflection symmetry the disks at c and −c differ by at most twice its error to the ellipse, hence |c| is bounded by a constant times that error. A triangle inequality with the centered disk then proves a comparable |t| lower bound even after optimal translation. Thus no estimate with exponent >1/2 is possible in the same class. We do not claim to exclude an exponent in (1/3,1/2], nor to improve Euclidean quantitative Saint-Venant.

The checker audits the exponents and exact area-preserving ellipse torsion normalization. The geometric and Sobolev arguments are analytic.

    sha256sum -c SHA256SUMS
    python3 check.py | cmp - replay.txt
