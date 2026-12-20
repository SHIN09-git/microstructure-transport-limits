# Sharp endpoint-rate bound for a weighted periodic interface cell

Research note, author checked; not peer reviewed, not a toughness experiment, and no priority or journal-tier claim. The result concerns a normalized scalar interfacial cost, not the elastic bulk term, a dynamic fracture law, or the full Griffith functional.

Let T be the unit d-dimensional flat torus (d≥2), and let 0<m≤a≤M. For |e|=1 define
```
E_p(e) = inf_{u in W^{1,p}(T)} ∫_T a |e+∇u|^p,   p>1,
E_1(e) = min_{u in BV(T)} ∫_T a d|e dx+Du|.
```
Suppose a is C^{0,s}, 0<s≤1; alternatively suppose a is C^{1,1} and put s=2. Then for ε=p−1 sufficiently small, uniformly in e,
```
−C ε ≤ log(E_{1+ε}(e)/E_1(e)) ≤ (ε/s)log(1/ε)+C ε.
```
C and the smallness threshold depend on d,m,M and the stated regularity parameters. The leading upper coefficient 1/s cannot be decreased over the corresponding class. No assertion is made here for an arbitrary merely measurable weight.

## Proof

**Lower bound.** For each competitor Hölder with measure a dx gives E_p≥E_1^p/(∫a)^{p−1}. Also E_1≥m by the triangle inequality for the total mass e. These estimates give the claimed lower bound without using geometric regularity.

**Local mass bound for a BV optimizer.** Subtract its mean; the direct method supplies u because the weight is continuous, and testing u=0 bounds |Du|(T)≤M/m+1. For the lifted function U=e·x+u(x), its L¹ norm on, say, [−2,3]^d is uniformly bounded by periodic BV Poincaré. For smooth positive a, its superlevel sets E_t={U>t} locally minimize weighted perimeter: apply Chambolle–Goldman–Novaga, Proposition 4.4 and Theorem 4.2, to F(x,z)=a(x)|z|. An almost-everywhere statement in t suffices here.

Here are the geometric constants needed, without dependence on derivatives of a. At a density point x of E_t, compare E_t with E_t minus B_r(x), for almost every r; the trace contributes at most M V'(r), where V(r)=|E_t∩B_r(x)|, so m P(E_t;B_r(x))≤M V'(r). The perimeter of E_t∩B_r(x) is at most P(E_t;B_r(x))+V'(r); Euclidean isoperimetry therefore gives V^{(d−1)/d}≤C V'. Since V(r)>0 for all r>0 at a density point, integration yields V(r)≥c r^d. Apply the same reasoning to the complement. The same removal comparison at a good radius in (r,2r), with V'(radius) bounded by the entire sphere area, gives P(E_t;B_r(x))≤C r^{d−1} for every x and r.

If an E_t of positive t meets [−1,2]^d in positive measure, a density point there gives V(1/4)≥c·4^(−d); all these points lie in [−2,3]^d and contribute at least t each to ∫|U|. Thus the L¹ bound gives a uniform essential upper bound on U on [−1,2]^d (if violated, take a good level below that violation); the same argument with the complement bounds U from below. Coarea now gives |DU|(B_r(x))≤C r^{d−1} for x in [0,1]^d and r≤1/4. In particular no jump-set smoothness or dimensional restriction is needed.

**Smoothing.** Let μ=e dx+Du and ψ_h a nonnegative even smooth mollifier supported in B_h with unit mass. The admissible smooth field v_h=e+∇(ψ_h*u) satisfies ∥v_h∥∞≤C/h by the preceding local mass bound; convolution is on the torus. Variation domination and Fubini give
```
∫a|v_h| ≤ ∫(a*ψ_h) d|μ| ≤ E_1+C h^s.
```
The last estimate uses Hölder continuity for s≤1 and first-order Taylor with even-kernel cancellation and Lipschitz gradient for s=2. Consequently E_{1+ε}≤(C/h)^ε(E_1+C h^s). Put h=ε^(1/s), and take logarithms using E_1≥m. For general C^{0,s} or C^{1,1} weights as stated, first prove this for positive smooth convolutions of a, with all constants uniform; then pass at fixed p using uniform convergence and the resulting multiplicative comparison of both infima. This avoids relying on a nonsmooth coefficient in the cited calibration theorem.

**Sharpness.** Take e=e_1 and a=a(x_1), with a unique minimum a_0 and a−a_0 comparable to distance to that minimum to power s nearby. For 0<s≤1 use a_0+b dist(x_1,Z)^s; for s=2 use a_0+b sin²(πx_1). Transverse averaging/Jensen and then Hölder with equality in one variable yield E_{1+ε}=(∫_0^1 a^(−1/ε))^(−ε). For E_1 the lower bound a_0 is attained by concentrating e dx+Du on the minimum section: in one dimension take u periodic with Du=δ_0−dx, and extend transversely. Near the minimum, log(a/a_0) is comparable to |x_1|^s, and away from it the log has a positive minimum. Integrating the two bounding stretched exponentials after x_1=ε^(1/s)y proves ∫ a^(−1/ε) is comparable to a_0^(−1/ε) ε^(1/s), giving the exact leading log coefficient.

## Provenance and replay

- [Chambolle and Thouroude, periodic interfacial homogenization (2009)](https://doi.org/10.3934/nhm.2009.4.127) is a source for the periodic cell problem.
- [Chambolle, Goldman and Novaga, plane-like minimizers and the stable norm](https://arxiv.org/abs/1205.1289) supplies the calibration link. The comparison in this note is for the regularization parameter p−1 on the already periodic cell, not the homogenization error in the size of a microscopic period.
- Run `python3 check.py | cmp - replay.txt`. It checks the explicit cusp integral identity in rational arithmetic at ε=1/n and exact rational bounds for that example. The dimension-uniform estimate rests on the proof above, not on sampling exponents.
