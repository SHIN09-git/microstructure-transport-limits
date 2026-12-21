# Kinetic contrast diverges uniformly over all mean free paths despite exact spectra, ports and cut

Author-side research stage. For the [matched-log-power, matched-port, matched-true-axial-cut family](../ct-spectral-twins-matched-cut/README.md), put w=1/n, the width of the minimum slit before refinement. In the same finite-specimen model of diffuse cosine-law walls and isotropic Poisson bulk scattering, the transmission quotient satisfies
```
G_A/G_B >= c / [w(1+log(1/w))]    for every 0<lambda<=infinity
```
for all sufficiently small w within the specified family, with a constant independent of both w and lambda. The [earlier one-bounce lower](../ct-spectral-twins-matched-cut-kinetic-scaling/README.md) gave this only at fixed positive lambda. This is a uniform mathematical scaling, not a uniform certified 500³ kinetic ratio or real catalyst result. Its scope is the **linear** isotropic scattering model, not interacting molecules, adsorption/ionomer effects or an experimental validation.

## 1. A stronger sleeve bound for B

The inlet chamber can be collapsed for an upper trial as in the [port-matched theorem](../ct-spectral-twins-matched-ports/README.md). Let the narrow sleeve have width w, fixed transverse depth b and axial length ell bounded below; use q rising from 0 to 1 only along this sleeve. At any starting event there, its clipped potential increment is bounded by min(1,R/ell,w/(ell |v_x|)), where R is its exponential distance to bulk scattering if finite, v_x its x-normal velocity component. Leaving the sleeve first can only reduce the available trial increment, because the potential then saturates. Following the same symmetric-kernel energy reduction as [the earlier sleeve proof](../ct-log-spectrum-kinetic-transmission/README.md), integrate only over starts in that sleeve or its artificial inlet.

If lambda≤w, ignoring wall truncation and using E R²=2 lambda² gives starts on x/y walls total O(lambda²), starts on inlet O(w lambda²), and interior starts O(w lambda) with reversible rate 4/lambda. Thus G_B≤C w lambda. If w<lambda≤1, for cosine departure at x walls the absolute normal component has density 2t, 0<t<1, and integrating min(2 lambda²,w²/t²) against this density gives O(w²[1+log(lambda/w)]), by splitting at t=w/lambda. At y walls and inlet the x-component density is bounded (a tangential projection of the uniform disk under cosine directions), and at bulk events it is uniform in absolute value; with bounded density the same integral is O(lambda w). Their starting measures are respectively O(w), O(w), and O(w/lambda), so no term exceeds the x-wall order. For lambda≥1 the previously established geometric bound, with saturation independent of scatter length, gives O(w²[1+log(1/w)]). In summary,
```
G_B <= C w lambda                                      (lambda<=w),
G_B <= C w²[1+log(min(lambda,1)/w)]                    (lambda>=w).
```

## 2. Replace portions of a real event chain by a certified resistor network

A has a right-boundary-attached pore fan, with open width at depth z at least c0 min(1,w+|z−z_*|), where z_* is the center of its waist, and has broad matched ports. This follows from the exact row widths: moving j coarse rows away from the waist increases the guaranteed width to at least min(floor(22n/125),1+12j)/n until caps, and exterior rows are wider. Use a smaller fixed c0 if needed. Our kinetic lower certificate retains only positive couplings between selected disjoint sets of events; Jensen bounds the energy on each pair of sets below by its constant kernel lower times squared difference of the two average potentials. At volume scale h comparable to lambda, two axis-adjacent cubes of side h within the pore are mutually visible because their union is convex. At a pair of points the joint kernel exp(−r/lambda)/(pi lambda² r²) is bounded below by c/lambda^4, so the coarse edge between cube averages has conductance at least c h^6/lambda^4≥c'lambda². Similarly, a boundary electrode square of side h and an aligned first cube at depths h to 2h have mutual cosine bounded below and separation O(h), giving surface-to-volume conductance at least c h^5/lambda^3≥c'lambda². The latter cube is offset from the face so shallow grazing does not spoil the bound. This argument only uses genuine physical event edges inside convex pairs or explicitly visible sets. No artificial reflection or rethermalization is imposed on the physical chain.

For each y strip of width h, use disjoint 2D grids of these cubes through the pore fan. Cubes fit in A by choosing h=1/M comparable to a sufficiently small constant times lambda, and using a contained fan width that increases by at most one cube per longitudinal step and then caps. Boundary alignment via integer M places the end electrode squares in the broad ports. The grid spreading estimate is as in the [bulk fan proof](../ct-spectral-twins-matched-cut/README.md): on each transverse row use uniform vertical currents across its chosen terminal prefix; distribute the adjustment to the next width using horizontal prefix imbalances. Axial and redistribution costs for width m are O(1/m) for unit current and unit edge weights. With the present edge weights costs multiply by O(lambda^-2). If starting width is a, the flow energy through length O(1) is O(lambda^-2[1+log(1/a)]), provided the initial narrow piece has length O(a), while the broad capped pieces cost O(lambda^-2). Grid rounding does not change the estimate: at each depth select the grid-aligned prefix entirely inside a fixed smaller cone; slow its expansion to one cell every fixed number of steps and cap at a fixed physical width. The harmonic sum between a and the cap gives the stated log.

### Many collisions, lambda <= 4w

Take h a sufficiently small fixed fraction of lambda. It is then much smaller than w, and the fan cubes span the waist with initial width comparable to w and with narrow span O(w). Apply the preceding construction on each side and the waist. Different y strips give disjoint copied networks; there are at least c/lambda across the fixed transverse depth. Each strip has conductance at least c lambda²/[1+log(1/w)], hence
```
G_A >= c lambda / [1+log(1/w)]  (lambda<=4w).
```

### Intermediate paths, 4w < lambda <= lambda0

Fix a sufficiently small absolute lambda0 (e.g. a suitable constant ≤1/8). Again divide y into strips of width h comparable to a small fixed fraction of lambda. In each, take a right-wall reflecting patch of height w/2 in the waist plus a bulk launch cube on each side at distance approximately lambda in depth, at inward distance approximately c0 lambda/16. All patch-to-launch points have mutual visibility: lateral inward distance along their line grows by at most a fixed small multiple of depth distance from the waist plus w, and the containing fan width above is larger. For precision, upstream or downstream z-displacement to the launch cube is between lambda/2 and 2lambda when h≪lambda and lambda>4w; the inlet x displacement is between c0 lambda/32 and c0 lambda/8. At any intermediate distance d from the waist the line lies within c0(d+w)/2 if the launch cube width is sufficiently small; matching y stays within its designated strip. The x-normal cosine at the source is uniformly bounded below by a small fixed positive constant. Thus the wall-to-volume joint kernel is at least c/lambda³ over the patch/cube pair. Patch area is comparable to w h and cube volume comparable to h³, giving conductance at least c w lambda.

From each launch cube to the corresponding reservoir use the previous cube fan, now with initial physical width comparable to lambda. The launch cube may be connected to the main fan by a bounded number of adjacent cubes at its broad-enough cross-section, adding O(lambda^-2) to a unit-current resistance. The two spreading series resistances are at most C lambda^-2(1+log(1/lambda)); the two patch-launch resistances at most C/(w lambda). These edges meet at the common average potential of the shared reflecting patch in the same y strip. Summing disjoint strips yields
```
G_A >= c / [1/w + (1+log(1/lambda))/lambda] .
```
### Long paths, lambda >= lambda0
The [direct wall-patch bound](../ct-spectral-twins-matched-cut-kinetic-scaling/README.md) gives G_A>=c w uniformly in this range by retaining no-collision legs to both ports.

## 3. Uniform quotient

For lambda<=w, divide the O(w lambda) B upper into the small-path A bound. For w<lambda<=4w the ratio t=lambda/w stays bounded and the same conclusion follows from the second B bound. For 4w<lambda<=lambda0, put M=1+log(1/w) and t=lambda/w. The product of the two loss factors is bounded by M+1:
```
[1+(M−log t)/t][1+log t] <= 1+M,
```
since lambda<=1 and (1+log t)/t<=1. Thus even across joint geometry/mean-path scaling the quotient is at least c/[w(1+log(1/w))]. Finally the long-path bounds give the same result directly. The common minimum cut is b w and decreases with n; this is not a fixed-positive-cut or fixed-feature-size theorem.

Run `python3 check.py | cmp - replay.txt` and `sha256sum -c SHA256SUMS`. The replay checks exact cone clearance examples, rational width-redistribution costs and the relevant kinetic edge scaling. The continuum proof above gives the uniform bound; the small checker is not an event-chain simulation.
