# A quantified-reach matched-cut complement counterexample below contrast 350
Research draft, not peer reviewed. A single fixed, globally C∞ continuum complementary pair on the unit three-torus retains both actual phase connectivities and all three windings, identical labeled topology, all six true Borel winding cuts, identical directed interface-normal area, exact half phase fraction and full all-real-offset D₂ equality. The same pair admits strict x directional conductivity ratios **>10.0002 at contrast 346**, **>10.10 at contrast 350**, and **>13.66 at contrast 500**, with a certified normalized reach **≥1.2×10⁻⁶**. These are three comparisons for one geometry, not an optimized threshold over all media. It strengthens [the quantitative reach construction](explicit-reach-complement.md), chiefly by a transverse-dependent weak voltage. This is no production tolerance, no claim of matching D₃/D₈ or every coordinate-plane area profile, and no real laboratory or PDE-mesh result.

## 1. New width profile, old regularity and exact geometry

Keep the rod, cutoff and smoothing parameters δ=.000025, p=.000024, ε=p/4 and the four rod centers from the quantitative parent note. Replace the old even width by the sharp even piecewise-affine width f, low plateau width r=.00033 and length a=.00014 centered at x=0, high plateau width 1−r and length ℓ=.33 centered at x=.5. Between those plateaus in x∈[0,.5] take the 26 monotone segments of the accompanying rational table. Its printed integers were rounded from a numerical search but the proof uses only exact fractions. The two selected segment durations are corrected by the two-by-two rational linear system for exact length and ∫f=1/2; every slope remains positive below 12. Reflect about x=0 and x=.5 and extend periodically. Mollify f by the same nonnegative even normalized C∞ κ_δ as the parent to obtain g. Use D(y)=dist(y,Z)*κ_{r/8}, F=g/2−D(y), and the unchanged paired circular-rod G and cutoff-softmax prescription to obtain the smooth A, with B its complement.

The geometric proof of the parent requires only ∫g=1/2, g∈[r,1−r], the two plateau identities over the enlarged patch chart, slope below 12 before convolution and smooth monotone centered y-fibers. All hold here: rod support plus its reach neighborhood .0000435 is below a/2−δ, and r/2−1.5ε>r/8. The derivative bound in the free part is max(12/δ,2/(r/8))≤480000, in the rod core max(2/(r/8),4/p)+2/ε=500000, and the blend/Hessian neighborhood proof uses the same constants. Normal gradient ≥.6 and segment-based periodic double-nearest-point proof therefore give reach ≥.6/500000 exactly. The complete straight fibers in the attaining cross-sections, the phase-exchange homeomorphism, reflected normal measure and paired volume cancellations are unchanged arguments. The proof uses explicit morphology, not continuity of topology or minimal cuts under arbitrary smoothing.

## 2. Strong trial

In A high, use the Piola current through the centered interval of width g(x) where z is outside the two low-rod support shadows. Its inverse-energy integral is (1/b_z) ∫(1+(g')²/12)/g with b_z=1−4(p+3ε). The joint convexity of this integrand in g,g' and convolution Jensen reduce its upper bound to the sharp f resistance R. Evaluate R by the exact plateau contributions a/r+ℓ/(1−r) and by twice the flared contributions
    [(1+s_j²/12)/s_j] log(f_{j+1}/f_j)
with positive segment slope s_j. The checker uses an upward rational log bracket certified by a partial exponential series, rather than trusting floating log rounding. Therefore κ_x(A)≥b_z/R exactly.

## 3. A finite weak voltage with exact piecewise-polynomial energy

First omit all rods and keep the unsmoothed width f. In the resulting B material the high strip is centered at y=.5 and has width h=1−f. Let v=dist(y−.5,Z), s=(v−h(x)/2)_+ and let U be the piecewise linear function of x on the same half-period knot set, with the rational values in the companion, U(0)=0 and U(.5)=.5. Extend by U(1−x)=1−U(x) and affine periodicity. Put d=4/5 and use the physical test voltage
    V(x,y,z)=U(x)+[x−U(x)]s/d .
Because 0≤s≤f/2≤.5<d, the trial uses the entire transverse low side and does not require truncation of s/d near 1. It is Lipschitz, periodic modulo the imposed unit x drop, and independent of z; the derivative jump at a transverse middle or at a piecewise-linear knot does not affect admissibility. In B high it has only x derivative u=U'. In B low, each side s∈[0,f/2] has
    V_x=A+B s,   |V_y|=|C|,
    A=u+(f'/2)(x−U)/d,   B=(1−u)/d,   C=(x−U)/d.
Hence the B-high energy per x is h u² and the B-low **unweighted** energy per x is
    2(A²+C²)q+2 A B q²+(2/3)B²q³,   q=f/2.
All terms are rational polynomials on each segment. Reflecting the half period gives the full sharp base energies E_H,E_L without numerical quadrature. The squared-gradient maximum L_V is bounded by the maximum of u² and the squared affine norm on the four vertices of each (x,s) trapezoid; the latter suffices because a convex function on a convex polygon has maximum no larger than the largest vertex value.

The actual B coefficient differs from the sharp base material by smoothing and the rod changes. Its **possible high additions** are supported in a set of volume at most
    Δ_vol=(δ²/2) TV(f') + 8(p+3ε)² .
For the first term use the symmetric hinge convolution response or the BV translation estimate with zero kernel first moment; the volume discrepancy of centered intervals is ∫|f−g|. The two subtractive A rod patches are enclosed in two xz squares of transverse side 2(p+3ε), times the entire y period. The two additive A rod patches make B more insulating and can only lower the energy of this trial, so need not be counted. The bounded contrast increment is ≤1. The same voltage is admissible in the actual smooth complement and proves
    κ_x(B,c) ≤ E_H + E_L/c + L_V Δ_vol .
There is no shape-limit assertion or numerical solver in this upper bound. Combining with the strong current gives the stated three strict rational trial comparisons. The checker gives 10.000212228…, 10.100707562… and 13.664004807… as lower bounds at the three respective contrasts. The total smoothing and rod penalty is already included.

Run python3 -B smooth_reach_contrast350_check.py. The fully rational table and energy certification are self-contained; the qualified smooth geometry follows the explicitly checked parameter margins and analytic parent theorem. The ratio says nothing about y/z and no numerical realization of the radius in a manufactured sample follows.
