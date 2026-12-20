# Finite grain/arm exchange cuts off the logarithmic junction coupling

Author-checked; not independently reviewed or measured. This note replaces the strict potential continuity on *long arm sides* in the [continuous bulk–junction comparison](https://github.com/SHIN09-git/microstructure-transport-limits/blob/39997d2ffc704461c1a63aae47d7be7fb0ce148d/grain-boundary-junction-bulk-log/README.md) by a linear exchange coefficient g. The grain and core are still perfectly bonded, as are core and arms. The narrow-plane model, fixed outer voltages, static scalar conductivities, and insulated exterior remain unchanged. This compares with an ingredient of [Sinzig et al.](https://doi.org/10.1149/1945-7111/ad36e4), not their full model or data.

## Statement

For each long side between a narrow conducting arm and a grain sector, allow different traces and add g∫|u_arm−u_grain|² ds to the variational energy, with the same g≥0 on all six sides. This gives conservative but finite exchange. Put ℓ=η/g; use ℓ=∞ when g=0, and ℓ=0 for the perfect-contact limiting condition. Set

    τ_eff = η log[(1+ℓ)/(ε+ℓ)],

interpreting the log as zero for ℓ=∞. With α=2π/3 and the other notation from the parent, uniformly in g≥0 and η∈(0,1],

    |E_ε,η,g(U) − min_d [Σ (σ_i/a)|U_i−d_i|²
                           + λ dᵀΛd
                           + (τ_eff/α) Σ_cyclic |d_i−d_(i+1)|²]|
       ≤ C (ε+η) ||PU||².

In particular the effective radial cutoff is comparable to max(ε,η/g), capped by an outer length of order one. If η→0 and g grows at most polynomially in 1/η, then τ_eff→0 independently of the sequence ε→0. In contrast if η log(1/ε)→A and η log(g/η)→B with A,B positive finite, then τ_eff→min(A,B). The limits on g refer to this dimensionless model with fixed outer scale; they do not specify measured transfer coefficients or manufacturing precision.

## Lower bound by three resistances in series

Use the same bounded-energy normalization, actual arm seam averages d_i, and annular interval C₀ε<r<r₀ as the parent. The arm-side arclength Jacobian is J(r)=dx/dr=1+O((ε/r)²). In one grain arc at radius r, impose only its two endpoint potentials, not the rest of the profile. The angular bulk resistance per dr is r α_ε(r)/η. The two exchange resistances are each 1/(g J(r)); minimizing the sum of their three quadratic energies with fixed total voltage difference yields

    W_ε(r) |u_i^a(r)−u_j^a(r)|²,
    W_ε(r) = η/[r α_ε(r)+2ℓ/J(r)].

This follows from Cauchy–Schwarz with resistance weights, with equality by distributing voltage drops proportional to resistances. Discard radial grain energy and exchange contributions outside the annulus. The integral coefficient can be replaced by η/(α r+2ℓ) up to O(η): the perturbation of its denominator has relative size at most C ε/r there, and the limiting density is bounded by η/(α r), giving an integrable Cηε/r² error. For bounded-energy arm traces, the means differ from d_i by O(√r) and each transverse fluctuation obeys ∫|e|²dr/r≤Cε, exactly as in the parent. The cross error in replacing u_i^a−u_j^a by its constant seam difference is therefore O(η) in the lower bound, using W≤Cη/r and no pointwise control of fluctuations. Finally

    ∫_(C₀ ε)^r₀ η/(α r+2ℓ) dr
      = (η/α) log[(αr₀+2ℓ)/(α C₀ ε+2ℓ)]
      = τ_eff/α + O(η),

with bounded uniform logarithm difference for all ℓ≥0. The same arm and fixed-core lower bounds as in the parent add with O(ε), without counting exchange or bulk energy twice. For g=0 the bulk and exchange lower terms are dropped directly; for perfect contact use the limiting resistance with zero exchange resistance.

## Upper bound by the relaxed angular profile

Take the parent's affine arm voltages A_i(x) and harmonic core with constant seam values d. For a middle-annulus grain write A=A_i(x(r)), B=A_j(x(r)), D_r=αr+2ℓ. The ideal endpoint drops are proportional to ℓ/D_r: choose grain endpoint values A−(A−B)ℓ/D_r and B+(A−B)ℓ/D_r; interpolate linearly over the actual grain arc. Relative angle and Jacobian perturbations have the same O(ε/r) bounds as above. For this fixed trial the combined angular and contact integrals differ from the ideal density η|A−B|²/D_r by only O(η) in total: each positive component is multiplied by a scalar of relative error O(ε/r) (zero components at the limiting parameters contribute nothing). Replacing A−B by d_i−d_j also costs O(η), since the pointwise error is O(r). Besides the parent's angular-coordinate radial derivative O(ε/r²), new radial derivatives are bounded by Cℓ/(r+ℓ)². Their squared integral against r dr is bounded uniformly, by scaling if ℓ>0 and vanishing if ℓ=0. Thus the middle annulus costs its leading logarithmic term plus O(η).

To meet the perfectly bonded core, beyond the middle annulus use the parent's continuous bulk extensions, blending to the relaxed profile only across an inner radial annulus of thickness comparable to ε and an outer one of fixed thickness. Outside the transitions the grain matches the arms exactly. The inner angular endpoint difference from the matched profile is at most C min(1,ℓ/ε). Hence its blending gradient costs O(η) after rescaling, and the added contact term on length O(ε) is bounded by C g ε min(1,ℓ/ε)²≤Cη. The outer transition has the same argument with ε replaced by 1. The remaining inner/core and outer bulk extensions have the parent's uniformly bounded geometric trace cost. If g=0 use the limiting relaxed profile with midpoint endpoint voltages, zero contact penalty and the same extensions; if g=∞ choose only matched profiles. This proves the upper bound, uniformly over g.

Neither the known mixed-junction angle nor an unscaled nonzero g alone ensures a finite bulk short in the joint vanishing-η limit. The result separates this statement from strongly coupled situations in which voltage continuity is an appropriate approximation. Run python3 check.py and compare replay.txt for exact series-law arithmetic (not a numerical solution of the continuous PDE).
