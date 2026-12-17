# One pore per axis suffices for a finite conductivity ambiguity above ten

Research draft, not peer reviewed. The earlier [fanned pore family](fanned-pore-array.md) used over one million pores per coordinate direction and protected half-widths 10^(-11) of the period. This different finite construction needs **only one pore per axis and has protected narrow-arm half-width 10^(-5) of the period**, yet at contrast 10^6 its conductivity ratio is **strictly above 10.4 in every direction for every pair in the specified independent envelope**. Both actual phases are connected and wind along all three axes; whole interfaces are ambient-homeomorphic; volume is half in each sample; all six true minimum geometric winding cut areas match; D8 is below 10^(-4) across all real offsets. This is a relative coarsening and handle-count reduction in a mathematical model, not a bound for unrestricted manufacturing errors, a positive-reach theorem, or a laboratory observation.

## Four fixed examples

| Pores **per axis** | Protected plus-arm half-width as fraction of period | Uniform upper bound on D8 | All-direction strict ratio lower bound |
|---:|---:|---:|---:|
| 1 | 0.000010 | 0.0000832487255 | 10.4 |
| 9 | 0.000010 | 0.000096237312 | 12.0 |
| 1 | 0.000005 | 0.00009531817421 | 16.4 |
| 25 | 0.000001 | 0.00009027708941 | 64.8 |

The rows are different designs, not jointly obtainable in one pair. Bounds in the final column are rational lower certificates; the checker evaluates the stated trial comparison within the declared data, not the actual homogenized conductivity. Period scale is arbitrary for this ideal continuum problem. For example at a 1 mm period, the first two rows have 10 nm arm half-width (20 nm full protected width); at a 1 cm period, they have 100 nm arm half-width (200 nm full width). Neither scaling makes the phase contrast, material response, geometry, disturbance tolerance or instrumentation physically available by itself.

## Shape envelope and geometry

Take the same sphere, cap rebalancing, cubically repeated grid of odd side m, disjoint gap shoulders, protected seams and paired phase construction as in the fanned pair. The constants below are rational displayed decimals. Let the grid centers be 2a(j,l)/m; the local plus section Q_w is defined by |y|,|z|<b and min(|y|,|z|)<w, with b=α/m. The true gap g=1−2R lies outside the sphere; denote by d(t) the distance to its two endpoints and periodic seam. Independently choose continuous positive star sections in each physical A and B gap within respective envelopes:
- A: from Q_min(b,r+p d(t)) to Q_min(b,r+(5p/4) d(t));
- B: from Q_r to Q_[r+min(r,d(t))/5].

Only the gap slopes differ from the previous reference prescription in the A envelope. Since p≥1/5, even the smallest A section contains the largest allowed B section; all shapes agree at the protected endpoints and seam. These independent choices do not round, displace, break or overlap the protected sections, and do not move the center grid or alter the common shoulders. Exactly rebalanced cap heights are allowed to change between specimens independently. The common shoulders follow the same slope-one single-width then square flare, to half-width β0/m, where β0=ζa, across the entire gap-to-inlet shoulder extent. The fixed sphere radius R exceeds the equal-volume sphere radius; the chosen cap maximum d_cap=0.053 is proved sufficient to bring the volume below one half from above, independently of allowed gap section. Oppositely directed caps are separated, and no cap intersects the common shoulder supports, protected corridors, central slices or test currents. The bounds on clearance, overlap, phase topology, straight-circle projections and Borel minimum geometric cuts are exactly the same as the fanned construction with these constants. In particular the common central row exists even at m=1; orthogonal outside connector families stay separated because their axial coordinate exceeds s0 while transverse radius is ≤a<s0. The volume removed by cap differences exactly balances the gap difference, yielding unchanged D8 ≤192gα².

| m | r | R | a | ζ | v | a1 | s0 | p | α |
|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
|1|.00001|.49251|.017|.95|1.4|.127|.4761|1.86|.00538|
|3|.00001|.49255|.061|.942|.55|.307|.4720|1.36|.00580|
|1|.000005|.49257|.0254|.902|.84|.202|.4674|1.74|.00578|
|5|.000001|.49253|.0421|.967|1.215|.198|.4821|1.80|.00561|

## Sharpened finite current energy at small pore count

The fanned support and its unit-flux affine Piola fields use the same current map, with core fan slope v and final patch a1 at x1=s0−(a1−a)/v. Three of the previous coarse overcharges are avoidable:
1. The actual length of fully wide gaps is g−4(b−r)/p, since the four linear sole-width flares occupy precisely the removed length, and they fit by the exact inequalities.
2. The wide common shoulder length is 2(R−s0)−2(β0/m−r), subtracting both slope-one flares on each side before charging the plateau. The final wide core length is exactly 2x1.
3. The actual fan center-speed squared bound is 2v²(1−1/m)², not 2v²; at m=1 the center is stationary. Use this along with square relative transverse slope term 2(ζv/m)²/3.

Each current remains in a disjoint support entirely in the high lower cubic comparator. Its reciprocal energy is the fanned formula with exactly these terms replaced, all one-width gap/shoulder and square-shoulder integral terms unchanged. The weak upper cubic comparison is the same clipped sphere-free voltage, using the updated a,R, and opening area m²[8b(6r/5)−4(6r/5)²]. Consequently each sample pair satisfies the directional ratio certified by the two symmetric extremal comparators. “Every direction” is not inferred merely from three componentwise bounds on a nonsymmetric sample; the comparison coefficient endpoints themselves are cubic.

Run python3 -B few_pore_geometric_cut_check.py to check all four exact certificates and the clearance, geometric descriptor, and statistical inequalities. Floating-point logarithms merely propose rational upper bounds which are then verified with a strict rational exponential Taylor comparison. No mesh, engineering stress, rounding-radius, dielectric-breakdown or other physical model is included here.
