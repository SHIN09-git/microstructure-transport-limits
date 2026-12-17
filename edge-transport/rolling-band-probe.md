# Certified flat bands and rolling radii make sparse registered height probes sufficient

Research draft, not peer reviewed. [The registered interface-height bound](registered-interface-sampling.md) took a single-sheet normal graph and a Hessian bound as inputs. For the useful special case of planar reference layers, **both graph structure and a quantitative derivative bound follow from independent localization of all boundary in narrow planar bands, known opposite side labels, and a two-sided rolling-ball radius**. A flat-layer change of variables further yields a sharper shear-based tensor enclosure, simultaneously all directions and independent of positive material contrast. This does not infer band localization or the rolling radius from the height probes, and is not a physical metrology performance claim.

## 1. Starting geometry and what it rules out

In a unit torus take finitely many disjoint x-normal interface bands, each half-thickness b0 around a reference plane. The boundary of the actual two-phase material is an embedded C² compact separating surface contained entirely in these bands. The intervening nonempty layers have known, alternating, pure phase labels. At every boundary point there are interior and exterior open tangent balls of radius ρ (ρ below the torus injectivity radius), with their interiors lying in the corresponding phases. Assume b0<ρ. Reference phase weights are the same as actual. A neighborhood of radius L around each reference plane can be chosen disjoint from every other such radius-L neighborhood, to localize the transport map; it need not fit into the band itself.

In a particular band recenter x=0 and let n be the unit normal at p pointing into the phase known to occupy the pure layer above the band. The bottom extremum of the corresponding top phase tangent ball is p_x−ρ(1−n_x). If this reached strictly below −b0, the open ball would meet the known pure layer of the opposite phase just below the band; a normal slice of the ball at that x has positive area. Likewise the other tangent ball cannot extend over the band's top. Hence
    ρ(1−n_x) ≤ min(p_x+b0,b0−p_x) ≤ b0.
Thus n_x≥1−b0/ρ>0 at **every** interface point. Every line perpendicular to the band crosses exactly once: crossings are transverse, all pass from the same bottom phase to the same top phase, and at least one occurs by the labels of the intervening pure layers. The surface in that band is therefore globally a single C² periodic graph x=u(y,z). No extra sheet or hole in the band was excluded by assuming it is already a graph; it follows from the strict two-sided geometric data. Defects outside the bands are ruled out by the localization prior, not by this local argument.

Put c0=1−b0/ρ. Then the observed graph has slope at most sqrt(c0^(-2)−1). The two tangent balls also imply that the absolute principal curvatures are at most 1/ρ, by comparing the second derivatives of the tangent graphs of the interface and each bounding sphere. For a flat normal graph the second fundamental form in coordinate tangent vectors is n_x D²u, with induced metric I+∇u⊗∇u. Therefore
    ||D²u|| ≤ 1/(ρ c0^3) = M.
This is an a priori planar reference estimate, not a bound for an arbitrary curved reference. For general role of reach and tangent estimates see [Boissonnat–Lieutier–Wintraecken](https://doi.org/10.4230/LIPIcs.SoCG.2018.10).

## 2. Measurements and refined geometry

Choose a registered Euclidean h-net on each flat reference two-torus and measure signed height along its perpendicular line, at uniform error at most ε. Let H be the greatest absolute reported height. The true displacement magnitude satisfies D=min(b0,H+ε+Mh²/2): at the maximum of either sign of u its gradient vanishes, and a length-at-most-h flat geodesic reaches a probe. Its actual slope is then at most
    G=min(sqrt(c0^(-2)−1), 2√(MD)).
The second bound follows from Taylor along a complete straight geodesic in the direction of the initial gradient and the inequality |u|≤D (choose step 2√(D/M)). Because the crossings are known to be unique and side labels known, a signed-height read can be implemented by at most max(0,ceil(log2(b0/ε))) noiseless binary label decisions on the registered ray, using bisection and returning the midpoint. This operation probes the ray; it does not certify the starting pure phases or the absence of a remote bubble. If the imaging setup cannot already certify full band localization, these probes alone are not enough. A round inclusion outside the localized bands illustrates why checking the two bounding planes is not a substitute.

## 3. Sharper exact distortion calculation for flat layers

Map the reference band by (x,y,z)→(x+χ(x)u(y,z),y,z), where χ=(1−|x|/L)_+ relative to the reference plane. Outside every chosen collar use identity. Require a=D/L<1. Each fiber map is strictly increasing and preserving its assigned phases, so the map is a periodic, phase-respecting bi-Lipschitz bijection. Its derivative has triangular block form with longitudinal entry α=1+χ' u∈[1−a,1+a], off-diagonal row b=χ∇u (norm at most G), and transverse identity. In the energy pullback set W=det DF·DF^(-1) DF^(-T). One transverse eigenvector orthogonal to b has eigenvalue α, and the remaining two-dimensional block is
    [(1+|b|²)/α, -|b|; -|b|, α].
This block has determinant one and trace α+(1+|b|²)/α. Its largest trace occurs at α=1−a and |b|=G, since it is convex in α, and the left endpoint dominates the right by 2a(G²+a²)/(1−a²). With
    T=1−a + (1+G²)/(1−a),
    Λ=(T+√(T²−4))/2,
the two active eigenvalues lie in [1/Λ,Λ]. The isolated transverse eigenvalue also belongs to this interval because Λ≥1/(1−a)≥1+a. Thus for the reference effective tensor K0 and actual K,
    K0/Λ ⪯ K ⪯ Λ K0.
The positive scalar phase weight pulls back exactly by the map; an imposed affine-plus-periodic field retains its mean under composition because the lift differs from identity by a periodic displacement. The result follows by minimization and applies for every positive contrast. The flat shear structure is essential to this stronger formula instead of estimating all three singular values by crude independent extrema.

## 4. Example and scope

Take ρ=.05, b0=.002, L=.09, h=.0005, H=0, ε=10^(-6) in period units, and reference planes spaced more than .18. Then M≈22.6056, D≈3.8257×10^(-6), G≈.0185992, and the enclosure factors are better than **[100/102, 1.02]**, so width multiplier is below 1.0404. With exact noiseless binary labels the 2000:1 initial half-width-to-error ratio permits 11 bisections per ray. A full uniform product h-net can still require millions of rays; the result is a certification strategy with realistic limitations, not small absolute acquisition cost in every geometry. The favorable measured maximum H=0 is an explicit example assumption. For a 1 mm period the band half-width corresponds to 2 µm, rolling radius to 50 µm, and height error to 1 nm; these are normalized parameter conversions, not claims of instrument capability.

Reproduction: python3 -B rolling_band_probe_check.py verifies the strict multiplier by exact rational trace comparison and the bisection arithmetic. It does not validate the band, radius, acquisition, or material in a physical sample.
