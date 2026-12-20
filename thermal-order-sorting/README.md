# Two finite-frequency face admittances certify proximity to a sorted thermal profile

Author-checked one-dimensional theorem, not an apparatus or sample validation. Standard layer-transfer or thermal-quadrupole matrices are described in [Pailhès et al.'s multilayer treatment](https://www.sciencedirect.com/science/article/pii/S1290072914000416). The contribution here is the strict sorting comparison and its quantitative stability for the difference of the two face admittances. The resistance-coordinate profile can arise from [the curved-interface storage model](https://github.com/SHIN09-git/microstructure-transport-limits/blob/cafb4918a3c389796aa905f8a199cc78b70ee8e5/short-bridge-order-by-storage/README.md), but this theorem does not require that realization.

## Statement

On total resistance length T let -u''+p w(y)u=0 with p>0 fixed and 0≤w≤W. On a designated interval inside the sample, hold the distribution of w fixed while allowing its ordering to vary; all profiles outside that interval are fixed, and can include unequal exterior slabs or prescribed end collars. Let D_L and D_R be the heat flux at the driven end under unit temperature there and zero temperature at the opposite end. Use S=D_L−D_R. Among all reorderings the decreasing rearrangement w_down maximizes S and the increasing rearrangement minimizes it. If the varying part has nonzero oscillation Ω, then

    S(w_down)−S(w) ≥ [2pT/B_W²] ∫_I y(w−w_down) dy
                    ≥ [pT/(2 B_W² Ω)] ||w−w_down||_L¹(I)^2 ,
    B_W = sinh(sqrt(p W) T)/sqrt(p W).

The first comparison also has a finite upper multiple of the same moment deficit, depending only on p,W,T. The exponent 2 is sharp. This provides an order certificate from two finite positive-p readings and a known resistance-coordinate histogram. It is not a claim that these two readings determine the histogram or recover an arbitrary ordering, and it does not maximize heat transfer or net thermal efficiency.

## Adjacent layer identity

In the coordinate with unit conductive coefficient, let a transfer act on (u,u'). A constant layer of length ℓ and density w has equal diagonal entries cosh(kℓ), upper-right b=sinh(kℓ)/k and lower-left p w b, with k=sqrt(pw) and the limiting form for w=0. Its determinant is one. For a full transfer [a,b;c,d] we have D_L=a/b and D_R=d/b, directly by imposing one endpoint's temperature zero. Thus S=(a−d)/b.

Let adjacent densities be w_H>w_L and their lengths arbitrary. Put H=[A,B;C,A] equal to the arithmetic mean of the two possible two-layer transfer products. The high-left product minus low-left product is δ D, with D=diag(1,−1) and δ=p(w_H−w_L)b_H b_L>0. This follows by multiplying the layer matrices; the offdiagonal entries of the two products coincide. Let P=[p0,q;r,s] be the incoming prefix (to the left), Q=[u,v;w0,x] the suffix, with det P=det Q=1. Both have nonnegative entries and diagonals at least one. If T_±=Q(H±δD/2)P, direct subtraction of the two ratios S gives

    S(T_+)−S(T_-) =
      δ [ 2A(uv+qs) + B(u²+s²) + C(v²+q²) ] / [(T_+)12 (T_-)12] .

To verify the expression, form J=QDP and K=QHP. The cross numerator before the factor δ is (J11−J22)K12−(K11−K22)J12. Expansion followed by p0 s−qr=ux−vw0=1 gives the bracket. In particular a swap favors placing the larger density on the left **regardless** of the surrounding layers.

The bracket is at least 2T: A,u,s≥1, v and q at least the suffix and prefix lengths, and B at least the two-layer length (read either product's upper right). Cooperative ODE comparison to the constant W stack implies (T_±)12≤B_W, and b_H b_L≥ℓ_Hℓ_L. Thus the strict swap improvement is at least 2pT/B_W² times (w_H−w_L)ℓ_Hℓ_L. An upper bound by another finite constant times this same product follows since the entries of all transfer matrices are uniformly bounded at fixed p,W,T, full upper-rights are at least T, and b_i≤C(p,W,T)ℓ_i. None of these constants need bounds on the number or thickness of layers.

## From swaps to arbitrary profiles

For a step profile, finite adjacent swaps sort the variable interval, leaving the prefix and suffix outside it intact. Each high-left swap reduces the first moment ∫_I y w by exactly (w_H−w_L)ℓ_Hℓ_L; this follows by integrating over the two adjacent intervals before and after the swap, even when their lengths differ. The changes telescope for S as well, so the two-sided moment-deficit comparisons follow. Reversing the swap rule proves the increasing minimum. For a bounded measurable profile, approximate by equal-cell means on the rearrangeable interval, which converge in L¹. Their decreasing and increasing rearrangements converge in L¹ to the true ones: the L¹ distance between sorted versions is the integral of the absolute differences of superlevel lengths, bounded by the layer-cake L¹ distance of the originals. Transfer matrices are continuous with respect to bounded L¹ coefficient convergence by Gronwall's inequality for their first-order ODE. This extends the inequality and extrema to the measurable case.

To get the advertised quantitative bound, let E_t={w>t} and I_t be the leftmost subinterval of equal length. Put δ_t=|E_t\I_t|=|I_t\E_t|. Even for the best possible exchanged portions of that length (just on either side of the boundary of I_t), the excess first moment is δ_t². Integrate levels and use Cauchy–Schwarz over the oscillation range Ω; since ||w−w_down||_1=2∫δ_t dt, the first moment deficit is at least ||w−w_down||_1²/(4Ω). A two-valued decreasing profile, perturbed by exchanging two equal intervals immediately adjacent to its single jump, has L¹ difference proportional to their length and first moment deficit proportional to its square. The upper and lower swap estimates therefore give a response deficit proportional to the square and prove sharpness. Constant histograms give no order question.

With measured S difference error ≤e, a computed rearrangement gap Δ from the known histogram gives an upper bound on L¹ distance using Δ+e in place of the true deficit, provided it is nonnegative. A negative upper value is inconsistent with the calibrated assumptions. No derivative at p=0 is needed. If p can be chosen freely in the model, the explicit guaranteed lower constant is maximized when x coth x=2 with x=√(pW)T (W>0); only this bound is optimized, not the apparatus or signal-to-noise ratio. The statement concerns ordering in resistance coordinate; transporting any size-of-error conclusion to physical thickness requires its independently known coordinate calibration.

Replay uses Python 3 and SymPy. It expands the adjacent-swap numerator as a polynomial and verifies the first-moment binary example: python3 check.py | cmp - replay.txt.
