# A strict time-support gap stabilizes the total blocking weight from a noisy low-frequency band

Research note, author checked, not peer reviewed. The [mixed planar diffusion model](../mixed-boundary-ddt-factor-four/README.md) determines only an effective signed time measure unless the known time support [a,b] is narrower than a factor four. For **b<4a** the blocking total is in fact algebraically stable in a worst-case bounded-error continuum band model. At **b=4a**, no-atom assumptions restore exact uniqueness but not uniform noise stability without a uniform concentration bound. These statements concern total conductance weights of normalized branches in an ideal linear parallel model, not the resolution of a cell measurement or the shape of each recovered population.

Assume both admitted positive measures have bounded total mass. Their effective signed measure ν=μ_T+D_4μ_B−μ_B has a uniform TV bound and support in the union [a,b]∪[4a,4b]. A data curve on 0≤ω≤Ω, Ω>0, gives T-transform values at s=iω, with arbitrary sup absolute error at most δ. We show there are C<∞ and γ>0, depending on the admitted fixed gap, band and bounds, such that any two feasible models' total blocking weights differ by at most C δ^γ for small δ. We give an explicit nonoptimized exponent. The entire continuum low-frequency band is the convenient statement, but the proof needs only O(log(1/δ)) suitably spaced frequencies for this same bound. No claim of optimal exponent or of recovery without a known diffusion-time support is made.

## 1. A bounded complex disk from low-frequency readings

Compare two feasible models, and let f(s)=∫T(sτ)d(ν_1−ν_2). The coth series from the first note gives a uniform analytic bound M on |s|≤R=π²/(8b): then |sτ|≤π²/2 and the series is uniformly absolutely convergent there after its constant. Let d=min(Ω,R/6)>0. By realness of the models, a difference bound 2δ on the positive imaginary segment also bounds the negative imaginary segment by conjugation.

In the w variable write h(w)=f(iw) and interpolate h at n+1 equally spaced real nodes w_j∈[−d,d]. On the whole disk |w|≤d the sum of absolute Lagrange basis values is at most `(2e)^n`: each numerator has n factors bounded by 2d, and the denominator's modulus at node j is `(2d/n)^n j!(n−j)!`. Summing and using n!≥(n/e)^n gives the bound. For the interpolation remainder let Ω_n(w)=∏(w−w_j) and use the exact Cauchy remainder integral with factor Ω_n(w)/Ω_n(ζ) on |ζ|=R. There |Ω_n(w)/Ω_n(ζ)|≤`q^(n+1)`, q=2d/(R−d)<1. Thus
```
sup_|s|≤d |f(s)| ≤ 2δ (2e)^n + C M q^n.
```
Balancing n yields `sup_|s|≤d |f(s)| ≤ C δ^α`, with α=log(1/q)/log(2e/q)>0, constants absorbing the known cap M. This only needs the n+1 low-band equally spaced nodes, with one half supplied by conjugation; using even n makes zero a node. No generic unstable analytic continuation theorem is invoked.

The kth derivative coefficient at zero is the kth signed time moment multiplied by a known coefficient of T. For k≥1 that coefficient has modulus at least 2π^(-2k). Hence Cauchy's estimate yields the moment discrepancy
```
|∫ τ^k d(ν_1−ν_2)| ≤ C δ^α K^k,   K=max(1,π²/d)
```
with the same bound for k=0. This estimate is deliberately exponentially expensive in moment order.

## 2. Approximate just the separated mass

When b<4a the mass on [4a,4b] is exactly μ_B([a,b]), because only the positively dilated blocking measure lives there. Put x=(τ−a)/(4b−a)∈[0,1], and let θ be the midpoint between the two support intervals in x. Their distance from θ is at least `g=(4a−b)/(2(4b−a))>0`. Use the degree-m Bernstein polynomial
```
P_m(x)=∑_(j≥ceil(mθ)) binom(m,j) x^j (1−x)^(m−j).
```
It is the one-sided binomial tail. On the support it approximates the right-interval indicator with uniform error ≤exp(−2g²m). For the nontrivial side this follows from Markov applied to the exponential of a Bernoulli sum, using log-mgf second derivative ≤1/4, then choosing the optimizing sign and t=4g. Integer rounding in the threshold does not diminish the needed gap: the lower-tail error uses j<ceil(mθ), which entails j/m<θ.

Bound the weighted coefficient norm of P_m as a polynomial in τ, with monomial τ^k having weight K^k, by `C_0^m` with `C_0=1+2(a+K)/(4b−a)>1`. Indeed x has this norm equal to (a+K)/(4b−a), 1−x has norm at most one plus that, and the binomial sum is submultiplicative. Combine its moment evaluation error C δ^α C_0^m with the signed TV bound times the indicator approximation error. Choose integer m near `α log(1/δ)/(log(C_0)+2g²)`. This proves the stated estimate with possible choice
```
γ = α·2g² / [log(C_0)+2g²].
```
The estimate degrades explicitly when the time intervals approach touching. It concerns one feature, not a strong-norm inversion of all populations.

## 3. Touching time supports: uniqueness without uniform stability

Let b=4a and fix the blocking/no-atom subclass, but with no uniform density cap. For small h>0 choose a unit-mass smooth nonnegative packet p_h supported in (a+h,a+2h) and another q_h supported in (4a−2h,4a−h). One candidate has μ_T=p_h and μ_B=p_h, so ν=D_4 p_h and blocking weight one. The other has μ_T=q_h and μ_B=0, so ν=q_h and blocking weight zero; transmissive total weight is one in both. Both are atomless and individually exactly identifiable on this model because their times are within [a,4a]. Their normalized admittance curves nevertheless differ by O(h) uniformly on every fixed compact nonnegative-frequency window: the effective packets both approach the same time 4a and T(sτ) has a uniform time derivative bound on that compact set. This establishes failure of uniform stability at the touching threshold even where exact uniqueness is restored. It does not cover priors placing a uniform cap on the density or prescribing total mass of both physical populations.

## Replay

Run `python3 check.py | cmp - replay.txt`. It checks exact rational Lagrange and contour majorants, polynomial weighted norm bounds, and the packet support geometry. No fit to noisy cell data is involved.
