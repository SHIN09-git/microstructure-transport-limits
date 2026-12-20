# Exact fixed-volume directional spectral budget for two-phase viscoelastic laminates

Author-checked research note; not peer reviewed. Quasistatic scalar AC transport or antiplane elasticity, dimensions at least two, no statistical isotropy constraint. This gives a sharp directional statement at specified phase fraction, complementing the [material-interval bands](../sharp-viscoelastic-relaxation-rate-bands/README.md). It applies the classical Bergman/Milton spectral framework (see [Milton](https://doi.org/10.1137/1.9781611977486) and [Cherkaev](https://doi.org/10.1098/rsta.2019.0106)); the lamination closure and pole-strength consequences here are not claimed valid for prescribed finite microgeometries.

### Exact directional measure class in lamination closure

Fix unit direction e and phase-1 volume f∈(0,1). With scalar phase-2 stiffness as reference and a=c₁/c₂−1, the normalized effective directional stiffness has form

    H(a)=1+a∫_[0,1] (1+a t)^{-1} dν(t).

For every geometry, ν≥0, ν([0,1])=f, and ∫(1−t)^{-1}dν≤1. To see the representation, P is the orthogonal projection onto zero-mean periodic gradient fluctuations and χ is phase-1 indicator. Write the corrected phase-1 field as η=χ(e+∇v). It satisfies (I+a χPχ)η=χe, giving the spectral measure of χPχ on χe and the mass f. Letting a↓−1 and using nonnegativity of H gives the integral inequality by monotone convergence; in particular ν({1})=0.

**Conversely every such ν is realized in the directional lamination closure.** For an atom m at t<1, use an inner normal series laminate with phase-1 fraction θ=1−t and outer block weight β=m/(1−t). Its normalized response in direction e is 1+θ a/(1+t a). Combine all inner blocks in an outer laminate whose normal is perpendicular to e, so moduli for this direction combine arithmetically. Fill the unused outer weight 1−∫dν/(1−t) with phase 2. The global phase-1 fraction is exactly f, and all atom weights match. The t=0 atom is pure phase 1. General ν is approximated weakly by finitely many atoms with the same total mass and no increased integral moment: quantize each t to the left endpoint of its mesh cell. The normalized effective function converges pointwise for real a>−1, and this defines the spectral measure of the directional closure. Finite constructions are sequential scale-separated laminate limits, not a promise of an exact geometry at one resolution.

### A sharp extrinsic pole mass

Suppose at s₀=−λ, λ>0, both local phase laws are analytic, c₁(s₀)<0<c₂(s₀), and a′(s₀)>0, as for sums of positive intrinsic relaxation amplitudes in a sign-opposed interval. Set t₀=−1/a(s₀)∈(0,1). The extra effective mass at λ is

    W(λ)= [c₂(s₀)/(λ t₀² a′(s₀))] ν({t₀}).

Indeed the only term with this atom denominator has residue c₂ a ν({t₀})/(t₀ a′), and a=−1/t₀ at the root. For the continuous part, the normalized Cauchy transform limit in a transverse complex approach gives no atom; this follows by bounded convergence after multiplying by the distance to the real pole. The sign and the coefficient are fixed by the causal spectral representation.

If m=ν({t₀}), the moment inequality and mass f imply m/(1−t₀)+(f−m)≤1. Hence the largest possible m is exactly min{f,(1−f)(1−t₀)/t₀}; it is attained in the lamination closure by assigning the remaining mass to t=0. More generally finitely many desired contrast atoms m_i at t_i>0 are jointly realizable precisely when Σm_i≤f and Σm_i t_i/(1−t_i)≤1−f, by the same remaining t=0 construction. This is a **contrast**-atom budget: if a single t generates poles in multiple physical rate intervals, those spectral weights are linked, not freely duplicated.

Replay: python3 check.py | cmp - replay.txt (exact optimal fraction allocation and a rational pole conversion).
