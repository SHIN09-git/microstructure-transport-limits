# No universal multiplicative tracer bound for the single zero-ended Manning profile

Author self-check, not peer review. Closing the finite continuation in [the thirteenfold certificate](../manning-zero-terminal-quantitative/README.md) shows unbounded ambiguity in the model class of [the pure-to-binary zero-ended construction](../manning-zero-terminal-design/README.md). For every finite target factor there is a pair of smooth strictly positive bounded tracer laws with identical thermodynamics within that pair, identical end members, exact same entire composition and intrinsic flux profiles and marker histories, yet with greater than the target ratio of the second tracer diffusivity at the unique stable marker. The alternate-force quadratic response can likewise exceed any specified ratio, while the response to the original force is identical. There is no **common** upper bound on the allowed tracer coefficients in this theorem; the large branch tends to infinity across the examples. The Gibbs law can vary across examples, though it is exactly shared within each pair. This does not establish arbitrarily large ambiguity for any fixed measured data vector including a fixed thermodynamic gradient, any known alloy, or under independent prior bounds.

## Continuation through the endpoint singularity
With the preceding notation set u=z₀−h and v=z₀+h=1/10−u. The existing exact continuation covers u≥1/100, up to the unsplit h=0 fold. For 0<u≤1/100 write g=(a,−b u,d), where b is a new unknown and the letter a in this section denotes the first chemical force component, not a tracer weight. The three determining equations, in fixed q₀,c₀, are

    q₁ u/(a+u) + q₂/(1−b) + q₃ u/(d+u) = κQ,
    v [q₁/(a+v) + q₂/(v−b u) + q₃/(d+v)] = κQ,
    c₁ a − c₂ b u + c₃ d = 0.

These are nonsingular also at u=0. At any strictly positive u the two original matching z roots are u and v. The replay verifies 80 rational preconditioned contraction boxes across [0,1/100], with a>1, d<−1, 0<b<1/2, v−bu>0, and the remaining denominator signs as required. The same midpoint-Newton enclosure as the earlier finite verification bounds the whole parameter slabs, not samples. At u=1/100 a narrowed interval image lands inside the final box of the finite certificate in the original g variables. Its uniqueness gives the same branch. Transformed residuals for u=1/100 are obtained by nonsingular linear combinations of the averaged/difference equations, so this matching also supplies a smooth implicit continuation. The case u=0 is only an endpoint of the transformed certificate; it is not an instance of the finite positive tracer theorem.

For each chosen u_*>0, all inequalities and fixed-point margins on the needed finite set of slabs persist in an open composition neighborhood of s₀ (all quantities depend continuously on c(s),q(s), and the q scale at s₀ was positive). Use a smooth h(s) supported in this neighborhood and taking h(s₀)=z₀−u_*. Both preexisting and desingularized formulas then apply along every needed h∈[0,z₀−u_*]. Patch the common collars as before. The exact forward heat profile and stable marker remain unchanged: only the admissible thermodynamic force and its two tracer realizations are selected.

## Quantitative divergence
The larger/smaller second tracer ratio is

    (v−bu)/(u(1−b)) ≥ (1/10−u)/u ≥ 9/(100u),

because the difference of the first numerators after multiplication by 1−b is b(1/10−2u)≥0. For the attainable alternate force f=(c₂,−c₁,0), the large branch's dissipation is at least (q₂/u)c₁²>(3/20)(23/50)²/u. In the small branch its first two weights are strictly below 1 and 2 respectively, since a>1, b<1/2, v≥9/100, and q₂<4/25. The rank-one term is bounded by λ times the diagonal quadratic term by Cauchy–Schwarz, so its alternate-force dissipation is less than (1+λ)×3<4. Thus the ratio exceeds 1/(128u). The common positive flux rescaling in the macroscopic realization cancels from both ratios. Observing one independently registered nonzero tracer component or imposing physical a priori rate bounds is substantively different from following the uncalibrated profile.

## Replay
Run python3 check.py and compare with replay.txt. Python's standard-library Fraction verifies exact signs, contraction, continuation overlap and explicit constants; the seed centers do not count as numerical evidence on their own.
