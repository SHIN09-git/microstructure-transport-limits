# The first force-controlled avalanche near a mixed-disorder threshold edge

Author-side analytic and numerical check for a global-load rigid-plate fiber bundle. [Kun et al. (2024), equations (1)–(4), (18)–(20)](https://arxiv.org/abs/2409.19159) give the misaligned spring geometry. [Allan, Danku and Kun (2026)](https://doi.org/10.1103/q77t-gl9f) report that independent geometry and strength disorder produce a square-root onset density and a finite-size crossover. Their abstract is enough to identify that motivation, but we did not have their full PDF for a definitive overlap check. This note computes the **first** avalanche's fixed-size tail and a limiting fixed-size crossover law. It does not explain the reported macroscopic phase boundary, fit its numerical values, or derive the large-avalanche exponent. Standard homogeneous branching/burst analysis has prior art, e.g. [Hemmer and Hansen (1992)](https://doi.org/10.1115/1.2894060). The nonconstant trigger intensity and explicit first-edge amplitudes below are the objects of comparison, not claims of priority.

## Mechanical setup

N unit-height independent springs bridge rigid plates. A fiber with nonnegative transverse offset x and local tensile strain threshold e>0 has critical global elongation and force at elongation t:
    
    τ(x,e) = sqrt[1+(2e+e²)(1+x²)] − 1,
    f(t,x) = K (1+t) [1 − sqrt(1+x²)/sqrt((1+t)²+x²)]
    
with a common K>0. Fibers are removed irreversibly in ascending τ order; continue to hold the total load at its value immediately before the first fiber breaks. The first avalanche size B_N counts the removed fibers before the first stable equilibrium at that fixed total force, or N if none. We use identical elongations across surviving fibers (not equal per-fiber axial force at finite x); local load sharing and correlated thresholds are excluded.

Assume bounded independent x and e, e has positive lower endpoint a and a continuous density there with g(a)>0. The offset has no atom at zero and has a density asymptotic to c x^(d−1) near zero, d>0, c>0; d need not be an integer, though smooth radial density in d transverse dimensions gives this power. Define
     
    b = (2a+a²)/(2(1+a)),       p=1+d/2,
    A = (g(a)c/d) b^(−d/2)/(1+d/2),
    J = f(a,0) / E[∂_t f(a,X)] .
     
As y↓0 the law F(y)=Pr(τ−a≤y) satisfies F(y)∼A y^p and its density f_Y(y)∼p A y^(p−1). Indeed, locally τ−a=(e−a)+b x²+O((e−a)²+(e−a)x²+x⁴). Equivalently invert the exact relation for e, with ∂e/∂t→1 uniformly over the near-edge integration domain x≤(1+o(1))sqrt(y/b). For the CDF integrate g(a)(y−bx²)c x^(d−1); for its derivative integrate g(a)c x^(d−1). Positivity and boundedness ensure finite J>0.

## Fixed geometry: exact asymptotic for every fixed burst size

For any fixed integer m≥2, let q=m−1 and
     
    V_q = (q+1)^(q−1)/q! .
    
Then
     
    Pr(B_N ≥ m) ∼ V_q [J p A^(1/p)]^q Γ(1+q(1−1/p)) N^(−q(1−1/p)).
     
The same asymptotic holds for Pr(B_N=m), since the expression at m+1 is smaller by an additional power. In the scalar uniform-near-zero offset case p=3/2, continuation beyond the first fiber has probability asymptotic to (3/2) J A^(2/3) Γ(4/3) N^(−1/3). In two transverse dimensions with smooth nonzero joint shift density at zero, p=2 and the one-step exponent is 1/2, a different model prediction, not the finite-size phase-boundary exponent quoted above.

**Deterministic transfer from force to ordered spacings.** Write the ordered elongations as τ₁<…<τ_N. After deleting the hypothetical first i fibers, define t_i by ∑_(j>i) f(t_i,x_j)=∑_j f(τ₁,x_j), using threshold order for indices. Since each force law is strictly increasing for t≥0, continuation past deletion i occurs iff τ_(i+1)≤t_i. The identity
     
    t_i−τ₁ = [∑_(j≤i) f(τ₁,x_j)]/[∑_(j>i) ∂_t f(ξ_i,x_j)]
     
with ξ_i between τ₁ and t_i follows by the mean value theorem. For fixed m and any fixed tolerance η>0, simultaneously for i≤m−1 the right side belongs to [i(J−η)/N,i(J+η)/N] except on an event of exponentially small probability. For this, all the first m thresholds approach a in any fixed neighborhood exponentially fast by a binomial bound; their offsets then approach zero by the explicit τ geometry. The empirical derivative at a concentrates exponentially by boundedness and independence. Uniform continuity and strictly positive derivative on a compact t,x neighborhood give t_i−τ₁=O(m/N) and then transfer the empirical derivative to ξ_i. The inequality does not require independence between forces and thresholds. Sandwich the burst event between ordered spacing events with constants J±η, then send η to zero after N→∞.

**Spacing calculation.** Given the minimum gap y above a, the other N−1 thresholds are independent with conditional density f_Y(y+u)/(1−F(y)), u>0. Put s=(AN)^(1/p)y. On any compact subset of s>0, the mass within qJ/N has order N^(−1) times f_Y(y), so the probability of q prescribed ordered arrivals with increments 0≤v₁≤…≤v_q and v_i≤iJ, in coordinates v=N u, is asymptotic to f_Y(y)^q times the region's volume. The prefactor is (N−1)_q/N^q→1, since the q selected points are ordered by coordinates, not by their labels. Cases with ≥q+1 points anywhere in the same window are of smaller order. Uniform passage under the minimum integral follows from f_Y(y+u)≤C(y+u)^(p−1) locally and (1−F(y))^N≤exp(−c N y^p) there. In scaled coordinates this gives an integrable polynomial times an exponential, including near s=0; outside the fixed local interval the minimum has exponentially small probability. The minimum converges to density p s^(p−1)e^(−s^p). Integrating s^(q(p−1)) therefore yields Γ(1+q(1−1/p)).

**Volume.** Partition rescaled unordered coordinates in [0,q]^q into unit boxes; each box corresponds to q preferences in {1,…,q}. Its sorted coordinates satisfy v_i≤i iff the ordered preferences are at most i. There are (q+1)^(q−1) such parking functions: park on a circle of q+1 positions, taking the first empty position clockwise at each preference; rotating all preferences bijects the empty final position among q+1 equally sized classes. The class empty at q+1 is exactly the linear model obeying the sorted-preference condition; no preference used or crosses q+1. Divide by q! for order and multiply by J^q for scale.

## Shrinking disorder: explicit crossover at x_max proportional to N^(−1/2)

Now take X=b_max U/√N, U uniform [0,1], independent of the same threshold law; let H=b b_max². Keep H≥0 fixed as N→∞. In coordinates s=N(τ−a) the limiting point process is an inhomogeneous Poisson process with cumulative intensity and density
     
    L_H(s)=g(a)∫₀¹(s−H u²)_+ du,
    l_H(s)=g(a) min(1,sqrt(s/H))      for H>0;
    l_0(s)=g(a)                    for s>0.
     
This follows by scaling the exact critical threshold at the corner and the standard rare-event multinomial limit on disjoint bounded intervals; the Taylor remainder is uniform for fixed H. The ordered variables converge jointly for each fixed index because L_H is continuous, strictly increasing and unbounded. Each force displacement iJ/N now has J=a asymptotically, since the maximal offset tends to zero over the whole bundle (so both force and derivative converge uniformly); this also follows from the deterministic transfer above. Consequently for each fixed m, the limiting burst tail is exactly the probability that the first m Poisson points T₁,…,T_m satisfy T_(i+1)−T₁≤i a for i=1,…,m−1. The boundary events have zero probability. Conditional on T₁, the counts in successive windows of width a are independent Poisson with increasing means; the process arrests the first time cumulative offspring falls below the number of removed fibers. This describes finite-size tails for fixed m, not the probability of a macroscopic burst of order N. For H=0 the limiting finite progeny law is the classical Galton–Watson law with Poisson(a g(a)) offspring.

In particular the limiting immediate-arrest probability is
     
    ∫₀∞ l_H(t) exp[−L_H(t+a)] dt .
     
It increases with H. Indeed represent the Poisson points as T_j=L_H^(−1)(S_j) with a common unit-rate Poisson process at times S_j. At fixed S>0,
     
    l_H(L_H^(−1)(S)) = g(a) min(1,[3S/(2g(a)H)]^(1/3)).
     
Thus every interarrival gap T_j−T₁ is nondecreasing in H, and every fixed-size tail event is monotone under this coupling. For H=0 the immediate-arrest probability is exp(−a g(a)). As H→∞ the probability of at least two fibers in this limiting process is
     
    ∼ a g(a)^(2/3) (3/2)^(1/3) Γ(4/3) H^(−1/3).
     
Use S₁∼Exp(1). For fixed S₁, the cumulative intensity advance across physical width a is asymptotic to a l_H(L_H^−1(S₁)); after multiplication by H^(1/3) it is dominated by C(1+S₁^(1/3)), from the explicit unsaturated sqrt law and same bound at saturation. Then 1−exp(−advance), integrated over S₁, gives the constant. These limits are taken **after** the N→∞ fixed-H point-process limit; they do not assert uniform estimates for a joint diverging H sequence.

## Replay and use

Run `python3 check.py | cmp - replay.txt`. The script enumerates small parking-function counts, checks the fixed-edge first-spacing limit by integration for a synthetic edge law, and computes the limiting first-arrest crossover. It is not a fit or reproduction of the inaccessible original 2026 full-text simulation. Exact few-fiber laws could be checked against those simulations before attempting any macroscopic finite-size or real-fracture inference.
