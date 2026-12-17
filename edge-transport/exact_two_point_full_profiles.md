# Exact two-point and complete three-axis sectional matching with unequal conductivity
Research draft, not peer reviewed.

## Proposition
Let T^3 be the unit periodic cube, let c>1 be the ratio of the pure scalar conductivities, normalize the high one to 1 and put η=1/c. For every integer m≥1 there is a complementary pair A,B of binary media such that (i) both constituent phases in each of the two samples have area fraction exactly 1/2 in every coordinate plane, and (ii) all ordered binary two-point distributions agree for every real spatial displacement. Nevertheless the x-direction conductivities satisfy
    K_A,xx ≥ 1/4,  K_B,xx ≤ 3η(1+8/m²).
In particular m=8 gives K_A,xx/K_B,xx ≥ 2c/27, exceeding 37.03 at c=500. There is no assertion about y/z ratio, exact three-point distributions, three-axis winding of the B high phase, experimental performance, or matching minimum separating areas. In this basic example the B high phase does *not* x-wind purely. A thin phase-preserving trade variant is separate.

## Proof: equal plane data and two-point statistics
Set a=1/m, ξ=a/3, s=y+z (mod 1), h(s)=2a dist(s,Z); with uniform s, h is uniform on [0,a]. Let S={h mod ξ<ξ/4}; then |S|=1/4. Put W={0≤(x−h) mod a<ξ}. The A high set is S∪W. B interchanges the low and high labels everywhere. Read the strict/weak comparisons exactly as defined here; the particular interface values do not enter cell energies.

For each fixed x, the x-slice includes the wall set W in h, a circular interval of length ξ on a circle of circumference a; its probability is 1/3 on the uniformly distributed h. The predicate S is ξ-periodic in h, so for *every* position of that interval, its intersection with S has probability (ξ/4)/a=1/12. A's x-plane area is therefore 1/4+1/3−1/12=1/2 for every x, with exact inclusion endpoints having zero plane area. At fixed y, the integration over z makes s uniform; at fixed z, integration over y makes s uniform. Integrating over x thus yields area 1/2 in the other two families at every level. Likewise for B.

Taking χ for A's high indicator and C(t)=∫χ(r)χ(r+t)dr, the B high-high function at each real t is ∫(1−χ(r))(1−χ(r+t))dr=1−2∫χ+C(t)=C(t). The remaining three ordered entries are determined by C and the common half fraction, so full two-point distributions match.

## Proof: finite variational separation
Let e=e_x. The A high set contains the whole x cylinder on the transverse set s∈S of measure 1/4. Send constant axial unit-mean current (4χ_S)e through it; it is divergence-free since χ_S depends only on y,z. Its reciprocal-energy upper bound is 4. Directly for every H¹ periodic corrector φ, (∫j·(e+∇φ))²=1 and weighted Cauchy–Schwarz gives K_A,xx≥1/4. Thus no tensor diagonality is presumed.

Define the continuous piecewise-affine function F_a(t) by requiring F_a(t+a)=F_a(t)+a and taking F_a(t)=(a/ξ)t on [0,ξ], F_a(t)=a on [ξ,a]. Evaluate the affine-periodic voltage v(x,y,z)=F_a(x−h(s)); because a=1/m, v−x is well-defined and periodic on T³. Almost everywhere ∇v=3(1,−h′(s),−h′(s)) in W and zero outside it. We have (h′)²=4/m² almost everywhere and |W|=1/3. W is entirely low phase in B, so its energy is 3η(1+8/m²). The periodic variational principle gives the asserted upper bound. All statements are finite contrast.

On the infinite periodic cover, B high is disjoint from W, and on each continuous path there, x−h(s) remains in one lifted open interval (ℓa+ξ,(ℓ+1)a). Hence no path joining a point to its period translate by e_x is shown or possible in the nominal B high phase interior. Since h is bounded and periodic, the x span of a lift of a component is bounded. The A straight cylinders give positive area Borel x cuts by projection, so this example deliberately does not match actual x cut areas. The ratio is a mathematical effective-property lower bound, not a measured ratio.

## Reproduction
The exact-rational companion verifies constants and by complete interval-partition checks tests the slice identity over each continuous range, not by a sampling grid. The proof gives all-period, all-real-shift identities. It does not rely on a numerical PDE or a voxel approximation.
