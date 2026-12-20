# Logarithmic sharpness for the number of Arrhenius dominance switches

Author-checked theoretical continuation of the [two-phase local power criterion](https://github.com/SHIN09-git/microstructure-transport-limits/blob/01844b2291d3281348e1205ff3813fc0b074b884/arrhenius-power-dominance-switches/README.md); not independently reviewed or measured. Same periodic scalar DC model and same distinction from fitted crossover temperatures in actual materials. The constructions depend on the requested count and may use extreme feature scales; noise is represented only by an observable sign margin, not an instrument model.

Fix any nonempty open band strictly within positive contrast. On a closed subband inside it, avoid x=1 (one always exists). Write z=(sqrt(x)−1)/(sqrt(x)+1) and [a,b] for its real z interval. For directional conductivity k set h=2xk'/k−1 so h(1)=δ:=2f−1. Two conclusions:

1. As a *prescribed* nonzero δ tends to zero, the supremum of the number of phase-power switches in any given band is of order log(1/|δ|). The upper bound on compact bands is the parent's Jensen bound; the following construction gives the matching order at every small prescribed imbalance.
2. If each of a sequence of alternating observations of h in a fixed compact band is required to have magnitude at least γ, its number of switches is O(log(1/γ)) for *all* microgeometries and volumes. The order is attained at f=1/2 in any positive open band. These are count bounds, not magnitude or cost estimates for finite experiments.

## A positive family with controlled polynomial switching

Let P(z) be a real polynomial bounded in modulus by one on the complex unit disk. Take its real-coefficient primitive F with F(0)=0. For real |ε₀|≤1/2 define

    k_ε₀(x) = sqrt(x) exp[ε₀ F(z)],
    h_ε₀(x) = (ε₀/2)(1−z²)P(z).

The second identity follows by differentiation. This response is a positive mixture of harmonic series conductivities. Direct proof: on the slit plane take principal sqrt(x). If x is in the upper half-plane, write sqrt(x)=r exp(iφ), 0<φ<π/2, and note Im z=2r sinφ/|1+sqrt(x)|² ≤ sinφ. Since F is real on the real segment and |F'|≤1 in the disk, vertical integration gives |Im F(z)|≤Im z≤φ. Hence the argument of k lies between φ/2 and 3φ/2, also at the upper rim of the negative axis by continuity. In particular Im k(−s+i0)>0 for s>0. The bounded factor exp(ε₀F(z)) gives k(x)/x=O(|x|^(-1/2)) near zero and infinity uniformly over the slit plane. Integrate k(ξ)/[ξ(ξ−x)] along a slit contour enclosing x; the small and large circular arc contributions go to zero. The opposite rim values are complex conjugates, yielding

    k(x) = (1/π) ∫₀^∞ [x/(x+s)] [Im k(−s+i0)/s] ds.

This is an elementary positive spectral representation for this special family; no general inverse synthesis theorem is needed. The density is bounded by C s^(-1/2), so positive discretization gives convergence of k and k' at any finite positive set.

For discretized responses preserve the exact desired normalized imbalance: before normalizing k(1), let d=G(1)−δ k(1), G=2xk'−k. On adding α+βx the residual changes by −(1+δ)α+(1−δ)β. Since |δ|<1 one can choose both α and β strictly positive and tend them to zero as the residual tends to zero, making equality exact. Normalize by the resulting k(1), and treat α and β as pure stripes and each positive atom A x/(x+s) as the serial stripe of weight A/(1+s) in the parent. Thus the finite laminate realization retains volume f=(1+δ)/2 exactly; the two strict positive pure weights give longitudinal winding of both phases. Any finite collection of strict signs and lower sign margins (reduced by an arbitrarily small amount) is preserved by choosing the discretization and then N sufficiently fine.

## Lower bounds

Let ξ(z)=(2z−a−b)/(b−a) and choose C≥sup_|z|≤1 |ξ(z)|, S=2C+1. The Chebyshev recursion gives |T_m(ξ(z))|≤S^m on the disk (use induction and 2C+1/S≤S). Use P_m(z)=S^(−m) T_m(ξ(z)). Because 0 is outside [a,b], |T_m(ξ(0))|≥1 (the real hyperbolic-cosine expression for |ξ|≥1). Given any small prescribed |δ|>0, take

    m = floor(log[1/(4|δ|)]/log S),
    ε₀ = 2δ/P_m(0).

Then |ε₀|≤1/2 and the constructed h(1) equals δ. At the m+1 ordered Chebyshev extrema of ξ on [−1,1], h has strictly alternating signs. The positive-atom and finite-period step above realizes at least m switches at the **same prescribed volume**.

For the half-volume margin use instead P(z)=z P_m(z) and ε₀=1/2. At those extrema its h magnitude is bounded below by c_[a,b] S^(−m), with c_[a,b]=(1/4) min_[a,b] |z|(1−z²)>0. Passing to the finite continuum preserves at least half that margin. Taking m=floor(log[c_[a,b]/(2γ)]/log S) for sufficiently small γ gives the claimed order. The real signs remain small for large m.

## Upper bound on alternating margins

For any geometry the parent's analytic half-plane argument bounds |h(z)|≤D_R=1+2(1+R²)/(1−R²) on |z|≤R. Fix r<R<1 with the compact band's z values in [−r,r]. Truncate the Taylor series at degree n. The Cauchy bound makes the error at most

    D_R (r/R)^(n+1)/(1−r/R).

Take n=O(log(1/γ)) so the error is strictly below γ. The polynomial has the same signs as h at the selected observations, and hence any sequence with M observed alternating switches gives M distinct real polynomial roots and M≤n. This bound does not count arbitrarily many unresolved wiggles beneath γ.

A physical transport curve may have no access to the geometry or contrast scales realizing the examples; nothing here inverts an experimental trace or says that the available measurements can resolve the designed switches. Run python3 check.py and compare replay.txt for exact polynomial construction and phase-2 fraction algebra, not a computation of an experimental curve.
