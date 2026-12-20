# Orientation law for a prescribed planar AT2 pin through a laminate

Research note, author checked, not peer reviewed. The [layered-fracture study of Brach, Hossain, Bourdin and Bhattacharya](https://doi.org/10.1016/j.jmps.2019.06.021) distinguishes propagation load in a surfing experiment from a weighted minimum surface energy. We study a different, deliberately simpler forward quantity: per-unit-length **damage-only** AT2 energy, with a prescribed straight zero-thickness pin line and damage allowed to vary periodically along it. There is no elastic driving force, crack-path optimization, dynamical propagation, or numerical/experimental claim about their anomalous-isotropy result.

Let the one-coordinate laminate weight a be periodic of period one, with 0<m≤a≤M, and fix λ>0. Let c∈[0,1] be the absolute cosine between the pin normal and layer normal: c=1 is a pin parallel to the layers. For 0≤c<1 all material offsets are sampled along one tangential period, of physical length 1/sqrt(1−c²). The straight-pin energy F(c) obeys:

- F is even (by signed continuation), concave in c, and strictly decreasing on [0,1) for a nonconstant laminate.
- F(0)=mean(a), and lim_(c→1−) F(c)=mean_s E_λ(s), with E_λ the registered [normal one-dimensional pinned scan](../single-length-pinned-crack-inverse/README.md).
- The limit differs from a *free-offset* exactly parallel pin, whose energy is min_s E_λ(s). That jump is strictly positive for each nonconstant a, and comes from taking a full tangential period before letting the angle vanish. If the exactly parallel offset is fixed, its cost is E_λ(s); no universal sign for the difference from the oblique limit is claimed.
- For c near one the energy excess divided by 1−c has a strictly positive, finite limit given by the difference of the two endpoint quadratic forms evaluated at the mean-scan field. For the tilt angle near zero this is a quadratic approach to the **averaged**, not minimized, cost.

## 1. Fixed-period variational representation

Let y be the normal coordinate, t the tangential coordinate, and x=cy+sqrt(1−c²)t the material coordinate mod one. Writing the damage as v(y,x), and averaging over the full physical tangential period, gives
```
F(c)= inf_v (1/2) ∫_(R×T) a(x)
  [λ(v_y²+2c v_y v_x+v_x²)+λ^(−1)v²] dx dy,
v(0,x)=1.
```
Here v is periodic in x and H¹, with trace as specified. The identity follows by differentiating at fixed physical t or y: the squared gradient is (v_y+c v_x)²+(1−c²)v_x². The normalization in x cancels the full tangential period length. The constant-in-tangent ansatz is not assumed for the minimizer. In higher dimensions this same result applies when imposing the stated periodic strip ansatz and invariance in directions common to the laminated and pinned planes.

For |c|<1, strict ellipticity in the two derivatives and the mass term give a unique minimizer by convexity and weak lower semicontinuity. Existence uses the admissible exponential v_0(y)=exp(−|y|/λ). The infimum of affine functions of c is concave, even since v(−y,x) reverses the cross term. Hence F decreases weakly for c≥0. At c=0 the exact minimizer is v_0, by separate one-dimensional minimization at each x plus a nonnegative tangential term. If c>0 and a is nonconstant, v_0 is not stationary: the only extra first-variation contribution at v_0 for a test w supported away from y=0 is
```
λ c ∫ a(x) v_0'(y) w_x(y,x) dx dy.
```
Choose a separated test supported in y>0, with nonzero integral against v_0', and a smooth periodic g in x with ∫a g'≠0, which exists because a is not distributionally constant. Thus F(c)<F(0). Concavity and evenness now force strict decrease: if 0<c_1<c_2, the secant from c_1 to c_2 is no larger than the strictly negative secant from 0 to c_1.

## 2. The degenerate endpoint is the mean of pinned scans

Define F(1) by the same infimum over H¹, even though its quadratic derivative term only controls (v_y+v_x). In the coordinates s=x−y, set w(y,s)=v(y,s+y). For each s the endpoint energy is the ordinary one-dimensional pin energy with coefficient a(s+y), giving the lower bound mean_s E_λ(s).

It is attained within the H¹ class. For y≥0 take
```
w(y,s)=U_R(s+y)/U_R(s),
```
where U_R is the positive Floquet solution decaying to the right. Analogously use the growing U_L for y≤0, which decays to the left. Each w has trace one at zero. Floquet log-slopes have fixed sign and absolute values bounded above and below away from zero by the positive impedance and coefficient bounds (uniform at the chosen λ). Thus w decays exponentially uniformly in s. Its y derivative is bounded by a constant times w; its s derivative is w times a difference of two uniformly bounded log-slopes, also bounded by a constant times w. The formulas hold in weak derivatives for merely bounded measurable positive a, since log-solutions are Lipschitz. Consequently this field and its inverse-coordinate version are H¹, giving equality at F(1).

F(1)<mean(a) for a nonconstant a. At c=1 the same perturbation of v_0 has first variation nonzero and is admissible, proving strict inequality without pointwise coefficient regularity. Independently, the full known-λ uniqueness theorem implies that E_λ cannot be constant unless a is constant (the constant weight with that value would give the same full scan); hence mean(E_λ)>min(E_λ) for every nonconstant a. The exactly parallel setting with one offset samples no tangential laminate oscillations, so tangential averaging and convexity reduce its optimum to E_λ(s).

Finally, concavity provides the chord bound F(c)≥F(1)+(1−c)(F(0)−F(1)). Use the admissible H¹ minimizer at c=1 as a trial at c<1: its energy is affine in c with finite slope, so F(c)≤F(1)+C(1−c). This proves continuity along the oblique family and a two-sided order. In fact write J_i(v) for the respective quadratic forms at c=i (with common trace), and v_1 for the endpoint minimizer just constructed. For each 0<c<1, the minimizing v_c satisfies J_0(v_c)≤J_0(v_1), by comparing its convex combination of J_0,J_1 with that of v_1 and using J_1(v_c)≥J_1(v_1). Thus the v_c are H¹ bounded, J_1(v_c)→F(1), and every weak cluster point must equal v_1 (uniqueness follows by separate strictly convex normal-line minimizations). Weak lower semicontinuity of J_0 then shows J_0(v_c)→J_0(v_1). The difference quotient is squeezed between J_0(v_c)−F(1) and J_0(v_1)−F(1). Its limit is J_0(v_1)−F(1)=−λ∫a (v_1)_y (v_1)_x, at least F(0)−F(1)>0. At a homogeneous a all costs instead agree identically.

## Replay

Run `python3 check.py | cmp - replay.txt`. This verifies with exact rational arithmetic the rotated gradient identity, ellipticity inequalities, and interval secant direction. The continuum formula and endpoint attainment are the written variational argument, not a diagonal finite-mesh numerical result.
