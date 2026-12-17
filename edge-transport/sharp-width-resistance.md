# Exact convex resistance extremes from a mean width, a protected end, and a slope bound

Research draft, not peer reviewed. The matched-square-throat examples preserve a **first moment of cross-sectional width**, while transport is driven by a reciprocal-square profile. In a registered one-dimensional square throat the exact range of every convex width integral follows from just the width moment, bounds, two endpoint widths, and a Lipschitz cap. The extremizers are simple certified ramps. This is both a positive measurement result (no full profile is needed to compute the interval) and an exact explanation of why one measured mean width may still be far too weak. The sharpness below is for **geometric width functionals**, not the full cell conductivity with arbitrary entrance and exit geometry.

## 1. Inputs and two profiles

On a registered interval [0,T], let r≤w(s)≤b, w(0)=r and w(T)=r+v with 0≤v≤b−r. Let w be S-Lipschitz, S>0, and the measured total excess width be A=∫_0^T(w−r). Assume feasibility. For every continuous convex f on [r,b], the minimum of ∫ f(w) is attained by the **same** profile
    w_min(s)=clip(c; L(s),U(s)),
    L(s)=max(r,r+v−S(T−s)),
    U(s)=min(b,r+Ss,r+v+S(T−s)),
where the single level c is chosen to reach the measured moment. The maximum is attained by an end-anchored **single trapezoid**:
- Set B=A+v²/(2S) and u*=min(b−r,√(SB)).
- Keep width r for duration T+v/S−B/u*−u*/S.
- Climb at maximal slope S to r+u*, pause there for B/u*−u*/S, and descend at slope −S to the final width r+v. 
All durations are nonnegative for feasible inputs. If u*=0 the result is just the constant r. Parts of zero duration are allowed. Ties or translating the lower plateau need not leave the extrema unique; the claims are equality of values. In the case S=0, all feasible profiles are the same constant, so no optimization is needed.

## 2. Proof of convex extremality

Each profile lies between L and U by its endpoint restrictions and width bounds. The clipped profile is feasible: L and U are S-Lipschitz, so is their clipping, its endpoints are prescribed, and the mean continuously and monotonically ranges from the pointwise lower to upper profiles as c ranges from r to b. Choose a supporting slope m for f at c. The function f(w)−m w is decreasing weakly up to c and increasing weakly thereafter. Thus pointwise on [L(s),U(s)] it is minimized by the clipping, and subtracting the same integral m∫w proves the lower extreme. Endpoint levels follow directly or by continuity.

For the upper extreme fix the peak r+u reached by an arbitrary feasible w. By continuity from start and final endpoint, almost every level between r and r+v is crossed at least once and almost every level between r+v and r+u at least twice. One-dimensional coarea (area formula for Lipschitz w) shows that the width occupation measure dominates the corresponding densities 1/S and 2/S on those two intervals: for any nonnegative test function g, ∫g(w) ds≥∫g(w)|w'|ds/S, and the right-hand side counts crossings. Subtract these compulsory measures. The remaining nonnegative measure is supported within [r,r+u] and has prescribed remaining mass and first moment. A convex graph is bounded above on that interval by its endpoint chord. Consequently the residual measure maximizes ∫f when concentrated at r and r+u with the forced two endpoint masses. Those masses are precisely the low and high plateau durations above with u in place of u*. Indeed the two maximal-slope ramps consume time (2u−v)/S and excess width (u²−v²/2)/S. Such a trapezoid explicitly realizes the bound when its masses are nonnegative.

It remains to optimize over u. For each feasible u>0 the extremal value is
    (T+v/S−B/u−u/S) f(r) + (B/u−u/S) f(r+u)
      +(2/S) ∫_r^(r+u) f(t) dt − (1/S) ∫_r^(r+v) f(t) dt.
At differentiability points its derivative is
    (B/u²−1/S)[f(r)−f(r+u)+u f'(r+u)] ≥0.
The first factor is nonnegative wherever the high plateau is nonnegative; the second is the convex supporting-line inequality. This function is continuous and the monotone derivative integrates on the interior of the feasible interval; endpoint values follow by continuity. Increasing u to min(b−r,√(SB)) preserves low plateau nonnegativity: the latter derivative is itself B/u²−1/S≥0 throughout that range. Thus optimal peak u* is attainable with the given moment. The fixed-peak reduction and monotonicity work simultaneously for every convex f. This is stronger than proving a maximum separately for w^(-2).

## 3. How this helps and where it stops

For a full square gap, f(w)=w^(-2) gives the exact inverse-area resistance range apart from a factor 1/4. For a Lipschitz axial square current, the extra reciprocal trial energy factor is at most 1+2S²/3 from the two moving widths. If that unit-flux current has separately certified periodic accesses of reciprocal energy E_access, use
    k_x ≥ 1/[E_access + (1+2S²/3) R_max/4].
If the whole high gap section is known to be exactly that one square, no hidden parallel path, an x-only potential across the slab gives
    k_x ≤ [4(1−η)+η/r²]/R_min
for coefficients 1 and η. It follows by integrating the two-phase reciprocal section mean and using η+(1−η)4w²≤[4(1−η)+η/r²]w². The factors are convenient, not generally sharp conductivities; they lose accuracy for large S or substantial low-phase leakage or access resistance. Retaining the actual axial derivative, intermediate profile probes, or a measured inverse-area profile can substantially improve the trial envelope; see [the axial slab result](slab-fraction-optimal-prediction.md) when only phase volumes in slabs are accessible. If the first moment is measured only within an interval, intersect the interval with feasible moments and use its low end for the maximal geometric resistance and its high end for the minimal one. These monotonicities follow by pointwise interpolation to the lower/upper envelope at fixed endpoints, since w^(-2) decreases.

For r=1, b=3, final width 2, T=4, S=1 and A=7/2, the exact inverse-square integrals are 5/4 and 11/6; both occur even on the integer time grid. With the normalized width moment and slopes of [the independently offset square-throat model](square-neck-endpoint-offsets.md), the exact inverse-square ratio of extremes is much larger than ten even though its measured first width moment is fixed. The geometric extremum has a long narrow plateau and makes two fast ramps to the maximal width; the minimum spreads available width over most of the interval. Their different local distributions, not their shared first moment, govern these geometric resistances. No material imaging or operating-resolution claim is built into this example.

Reproduce exact arithmetic with python3 -B sharp_width_resistance_check.py. Its discrete example exhausts all compatible integer lists; the general proof is written here.
