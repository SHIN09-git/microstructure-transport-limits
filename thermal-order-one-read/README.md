# One finite-p thermal face reading bounds order, with sharp clamping-distance dependence

Author-checked one-dimensional result, not instrument validation. It strengthens the [two-face rearrangement certificate](https://github.com/SHIN09-git/microstructure-transport-limits/blob/94e20586276c7a183b7a023ace9e2a4c3f6e2c2e/thermal-order-sorting/README.md): arbitrary cumulative order, individual face comparisons, a sharp single-face certificate, and exact envelopes when only regional storage masses are known. This is the resistance-coordinate model with a prescribed opposite Dirichlet temperature, not an unknown external impedance problem.

## Cumulative comparison

Let 0≤w≤W on [0,T] and p>0. Write D_L(w) for the positive input admittance with left temperature 1, right temperature 0; D_R for the reversed boundary data. Their energy formula is the minimum of ∫(u'^2+pwu²) under those data. Fix two coefficients w_1,w_2 of equal mass, and suppose

    F(y)=∫_0^y(w_1−w_2) ≥ 0 for all y.

No equal-histogram condition is needed for this comparison. Then D_L(w_1)≥D_L(w_2) and D_R(w_1)≤D_R(w_2), both strict unless F vanishes identically. More quantitatively, with B_W=sinh(√(pW)T)/√(pW) (the W=0 formula is T),

    D_L(w_1)−D_L(w_2) ≥ (2p/B_W²) ∫_0^T(T−y)F(y)dy,
    D_R(w_2)−D_R(w_1) ≥ (2p/B_W²) ∫_0^T y F(y)dy .

There are upper bounds by finite constants times the same weighted integrals, depending only on p,W,T. The difference of the two admittances consequently also obeys the older unweighted two-sided estimate, with a strictly stronger lower constant 2p/[B_W cosh(√(pW)T/2)] when pW>0. In the first comparison a genuine far-side gap is beneficial: every point at resistance distance at least a from the clamped opposite face receives weight at least a.

For proof interpolate w_λ=w_2+λ(w_1−w_2), and let u_L,u_R denote its two normalized solutions. The variational derivative of admittance with respect to λ is p∫(w_1−w_2)u², by comparing the old and new minimizers, whose solutions converge in H¹ with the bounded coefficient perturbation. Integrate by parts using F(0)=F(T)=0. The left derivative becomes 2p∫F u_L(−u_L'), and the right one −2p∫F u_R u_R'. Both solutions are nonnegative and convex. The transfer's positive upper-right B gives −u_L'(T)=u_R'(0)=1/B≥1/B_W (comparison to constant W), so by convexity −u_L'≥1/B_W and u_L≥(T−y)/B_W, with the right version mirrored. For the upper bounds all endpoint slopes are uniformly bounded by transfer and determinant estimates; this also bounds u_L by a multiple of T−y and u_R by a multiple of y. For the improved two-sided lower bound compare u_L+u_R to the constant W profile with both end temperatures one; it is at least sech(√(pW)T/2). Integrate λ. This proof applies directly to bounded measurable profiles; no discrete layer sorting is required.

## One-reading order certificate

Fix the histogram of w on a varying interval I, holding other layers fixed. Its descending rearrangement w_down has cumulative order over every competitor, and hence **maximizes D_L alone**. The ascending one minimizes it. Suppose Δ=D_L(w_down)−D_L(w) is the observed true deficit, and Ω>0 is the varying profile's oscillation.

* If I stays at least a>0 resistance units away from the clamped opposite face, then
  Δ ≥ [pa/(2B_W² Ω)] ||w−w_down||_L¹(I)^2.
* Without a far-side exclusion, the universal bound is
  Δ ≥ [p/(4B_W² Ω²)] ||w−w_down||_L¹(I)^3.

For the first bound use F supported in I and ≥0, and the layer-cake estimate from the preceding sorting theorem, ∫F≥||w−w_down||_1²/(4Ω). For the second, integration in y gives ∫(T−y)F=∫(w_down−w)(T−y)^2/2. At each superlevel, the least loss for an exchanged set of length δ on either side of the descending jump at b is obtained with the two adjacent intervals, with loss (T−b)δ²≥δ³ because b+δ≤T. Integrate levels, and use Jensen and ||w−w_down||_1=2∫δ. This proves both constants. Uniform additive error e on the one finite-p reading is handled by replacing the true Δ by its upper estimate measured deficit plus e, if consistent. The histogram, model coefficients and opposite temperature are still known inputs.

At positive far-face distance, swapping two adjacent short intervals near a two-level jump gives a quadratic gap with L¹ distance linear in their length. Without standoff, move the jump to T−ε and swap [T−2ε,T−ε] with [T−ε,T] in a binary profile. The weighted cumulative area is of order ε³ and the L¹ distance of order ε, within the same bounded-density class (histogram may vary with ε). These examples prove sharpness of the respective uniform exponents. They do not assert that cubic is the best exponent for every one fixed histogram or one fixed interior jump.

## If the histogram is unknown but layer masses are known

Suppose only the mass m_i and range [l_i,h_i] are known in each of several pairwise disjoint registered intervals I_i of length t_i. Then the exact extremizing profiles for D_L are binary in each interval, with h_i on a leftmost interval of length (m_i−l_i t_i)/(h_i−l_i) for the maximum and on the rightmost interval for the minimum; the remainder is l_i. Constant ranges need no split. For any feasible profile those extremes bracket every local cumulative integral and their regional totals agree, so they also bracket the complete-stack D_L by the theorem. The endpoints are attained in the class of measurable profiles, with two closed-form transfers per interval and unchanged known regions. This gives a sharp prediction interval without knowing the histogram or internal order, not exact identification of the unknown specimen. If smoothness or fixed minimum layer thickness is an additional prior, these endpoints are not automatically exactly attainable.

Replay verifies sample sharpness integrals, not instrument behavior: python3 check.py | cmp - replay.txt.
