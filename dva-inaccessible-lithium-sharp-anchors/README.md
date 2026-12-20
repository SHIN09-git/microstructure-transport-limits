# Which inventory losses remain identifiable with inaccessible lithium and a swelling trace?

Author-side checked math and exact synthetic replay; no independent review, experiment, or priority claim. Weng, Siegel and Stefanopoulou [Section 3.3 and Eqs. (19)–(22)](https://doi.org/10.3389/fenrg.2023.1087269) explicitly formulate inaccessible stoichiometry windows, explain why fixed-window capacity ratios survive, and report the nominal comparison in their Table 1. Wang et al. [Nature Energy 2026](https://doi.org/10.1038/s41560-026-02087-6) pair differential voltage with thickness to identify features in the active materials and corroborate interpretations with other modalities. The mathematical question here is narrower: quantify which *absolute cyclable lithium inventories across ages* follow from fitted normalized coordinates, and what independent anchors remove their ambiguity. This is not a reanalysis of either team's physical degradation assignments.

## Affine gauge and exact identified set

Let i index the two electrodes. At age t, denote the fitted reference-normalized stoichiometry u_i(t,q)=u_i(t,0)±q/P_i(t), with fitted window capacity P_i(t)>0. Physical stoichiometry x_i(t,q)=a_i+b_i u_i(t,q) has unknown offset a_i, width b_i>0 and 0≤a_i≤1−b_i; physical capacity Q_i=P_i/b_i. The two current signs cancel in total cyclable inventory I = Σ_i Q_i x_i. Put c_i=a_i/b_i and D_t=Σ_i P_i(t)u_i(t,0). Then

    I_t=D_t+P(t)·c.

This identity is invariant under which q in the same fitted window is used. If physical reference curves are not independently anchored on absolute stoichiometry, any admissible a_i,b_i is compatible with the same fitted OCV functions expressed in reference coordinates, through composition with their inverse affine maps. Adding a thickness trace does not break this affine freedom if its half-electrode reference functions are also given only in those same normalized coordinates: compose them identically. An independently known physical transition stoichiometry or absolute thickness-versus-stoichiometry reference is not such a trace; it can provide an anchor. This is a structural ambiguity even with exact known normalized fitted parameters, separate from uncertainty in fitting the parameters in the first place.

Under a fixed reference gauge across ages, and known feasible convex interval or polyhedral bounds on c, absolute inventory anchor errors give strips

    I_j^−−D_j ≤ P(j)·c ≤ I_j^+−D_j.

Every remaining c is realized by an affine gauge whenever its widths can be chosen as allowed; with known fixed widths the box is 0≤c_i≤(1−b_i)/b_i. If widths are merely individually interval-bounded, the projection can use the largest attainable (1−b_i)/b_i unless other calibrations couple them. Thus the sharp attainable interval for ΔI_t=I_t−I_0 is the affine image of this polytope, with direction P(t)−P(0). Compute endpoints by linear programming, and certify the sign only when the interval lies on one side of zero. With no electrode capacity change, P(t)=P(0), the difference is exactly D_t−D_0. With active-material loss this cancellation is not automatic even under a common fixed reference gauge. Fixed b_i still gives true electrode capacity ratios equal to P_i(t)/P_i(0); age-dependent b_i can alias such ratios as well without producing a different normalized voltage/dilation trace, unless constrained by physical anchoring.

## Sharp anchor criterion and conditioning

For exact anchor rows P(j), assume there is a feasible offset in the interior of the prior box (state explicitly because a boundary face can itself identify an offset). A target linear combination of I_t is point-identified exactly when its corresponding row is in the span of the anchor rows. Sufficiency is substitution; necessity uses a null direction with nonzero target and small positive/negative movements within the interior. In particular one absolute reference inventory identifies a later inventory iff the new P vector is parallel to the reference P; two anchor ages with nonproportional electrode-capacity vectors identify all inventories without separately identifying each width. When using two uncertain anchors with P-matrix B, propagated endpoint error before other clipping is exactly Σ_j |(v B^−1)_j| ε_j for target row v. This quantifies why two anchor ages with nearly the same electrode ratio are weak. Absolute Q_i itself still needs b_i by independent measurements; one I anchor does not supply those two widths.

## Exact example and published context

The rational replay fixes widths (4/5,1/2) and uses synthetic P(0)=(2,3), P(t)=(2,2), D₀=2, D_t=47/20 and I₀=3. The feasible c_n is [0,1/4], c_p=(1−2c_n)/3, so ΔI=7/20−c_p∈[1/60,11/60]. A second synthetic data case shifts D_t down by 1/10; the interval crosses zero, so opposite physical lithium changes are consistent with the same normalized curves and initial anchor. These are synthetic cases, not inferences from experimental data.

Weng et al. Table 1 gives, for Mohtat and Weng cells respectively, nominal fitted/theoretical areal-capacity ratios 2.66/4.86 and 2.46/4.53 positive, 2.70/3.02 and 2.46/2.83 negative. These are distinct cell sets, not aging timepoints, and no new phase estimate is drawn from them; here they only illustrate why treating every width as 1 is not an innocuous default. Run python3 check.py and compare stdout with replay.txt.
