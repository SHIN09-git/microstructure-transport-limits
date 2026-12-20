# Four bias plateaus identify the unknown reversible branching law

Author-checked structural result; not independently reviewed or fitted to data. Same ideal **common source-state branching** reversible cycle as [the preceding result](https://github.com/SHIN09-git/microstructure-transport-limits/blob/421e694add4a41e37761e6f8b40e4fb0321a410a/microkinetic-reversible-common-branch/README.md), but now both the exponential branching slope γ>0 and the equilibrium bias u_eq are unknown. The law is ρ(u)=exp(−γ(u−u_eq)). All measured biases below avoid equilibrium (nonzero net DC); arbitrary ideal parallel capacitance is still allowed. The extra information comes from an electronic readout plateau, not a Tafel interpretation. Below, a plateau means a limit of an exact normalized rational response if such data are offered, not an instruction to drive a real cell to arbitrarily high frequency.

## DC-only ambiguity with unknown branching scale

Even a full exact steady curve may not identify γ or the number of states if both are unknown. For example put t=exp(−γ₀(u−u_eq)) and write the inverse steady response as S₀(u)/(1−t) for any positive exponential sum S₀ and fixed common gain. Then identically

    S₀(u)/(1−t) = (1+t+⋯+t^(m−1)) S₀(u)/(1−t^m).

Both numerators are positive exponential sums and can be realized by choosing positive rate prefactors and a common gain in the respective cycle models; choose original exponents so the shifted groups are distinct. Thus m times the branching slope and m times the nominal stage count can mimic the same DC curve. This construction does not claim ambiguity at a known fixed count or within all models satisfying additional activation-slope restrictions.

## The information in four equally spaced bias plateaus

Normalize by the steady current *without* multiplying by an unknown n. For the intrinsic faradaic admittance, with or without an added ideal parallel capacitance, set

    F(u) = lim_(Ω→∞) Re[Y(iΩ;u)/I_ss(u)]
         = mean(β_i) + γ/[exp(γ(u−u_eq))−1].

The first equality in the model follows from the preceding transfer equation; the parallel ideal capacitance is imaginary at every positive Ω. The dependence on branch slope and equilibrium is independent of n; the unknown constant offset is the mean of the slopes.

Choose four consecutive biases u_j=U+jh, h>0, none at equilibrium. Writing R=exp(γh)>1, the four values are a single nonconstant fractional-linear transformation of (1,R,R²,R³). By cross-ratio invariance,

    (F₂−F₀)(F₃−F₁) / [(F₁−F₀)(F₃−F₂)] = R+2+R^(-1).

Every denominator difference is nonzero since the Möbius transformation is invertible and there is no selected pole. The right side is strictly increasing for R>1, hence determines γ. The unique Möbius transformation mapping any three of these inputs to their observed outputs then determines its pole at R^((u_eq−U)/h), and hence u_eq, along with the constant offset at infinity. These steps do **not** by themselves determine n. Once ρ is known, the corrected inverse DC exponential sum from the preceding note determines n and the multiset (cA_i,β_i) under distinct-slope assumptions; cycle order and gain then follow from the earlier separated C₁ data if the nonresonance hypothesis also holds.

## Finite bounded-frequency version

For exact observations one need not actually know any infinite frequency plateau. Suppose n≤n_max and at each of those four biases read the complex admittance at n_max distinct positive imaginary frequencies in any fixed nontrivial band. For any two consistent candidates, normalize by the same measured DC, cross multiply the two normalized faradaic rational functions plus their ideal capacitive terms, and obtain a real polynomial of degree at most 2n_max−1. Its n_max positive imaginary zeros and their conjugates force it to vanish identically, including equality of the real plateaus. Thus the finite data give the same uniqueness of γ and equilibrium independent of stage count; further calibrated finite DC and AC bias sets supply the previously stated order/gain result. This theorem assumes the specified rational model class rather than permitting arbitrary analytic responses with the same finite samples.

On a compact prior separated from γ=0 and all four biases separated from equilibrium, the four-plateau formulas are conditionally Lipschitz under small absolute plateau errors: the cross-ratio denominator is bounded away from zero for fixed distinct spacing, inversion R has nonzero derivative, and the three-point Möbius fit is nonsingular with finite pole and nonzero residue on the prior. This only concerns the derived plateau data, not uniform practical plateau extraction from an arbitrarily narrow noisy AC band. Frequencies, uncompensated resistance, other circuit elements and real-state chemistry would need independent modeling.

Run python3 check.py and compare replay.txt. It checks an exact six-versus-three stage-count DC alias and the cross-ratio identity from four rational synthetic plateau values. No electrochemical measurements or recommended reagents are involved.
