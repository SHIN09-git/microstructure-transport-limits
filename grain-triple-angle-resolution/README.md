# A weighted triple-junction design separates energy from stiffness, with sharp angular-noise rates

Author-checked mathematical materials draft; no independent review or experiment.

The [equal-junction ambiguity](https://github.com/SHIN09-git/microstructure-transport-limits/tree/913ca004f7d6b24b4ba15590d675b6024e2561e6/grain-triple-hidden-anisotropy) shows that unknown compensated mobility can hide a sixfold energy from arbitrarily many unforced trajectories. [Morawiec's capillarity-vector inverse](https://doi.org/10.1016/S1359-6454(00)00126-9) uses relative junction-force data. Here we propose one *weighted* test family and give a quantitative, exact distinction between what geometric angle data constrain about the energy and about the stiffness. The weights and common angular factor are calibrated priors, not assumed features of measured crystalline misorientations.

## Setup and main bounds

Use the same planar, even π-periodic, C² energy γ, normalized by mean γ=1, stiffness ρ=γ+γ'' and endpoint force F=e^(iθ)(γ+iγ'). Consider a known shared angular factor in a weighted triple with forces a_j F(θ_j), weights
```
(a₀,a₊,a₋)=(2cosβ,1,1),   (δ₀,δ₊,δ₋)=(0,π+β,π−β),
β/(2π)=(sqrt(5)−1)/12.
```
The weights obey strict triangle inequalities. The isotropic reference at central angle θ is θ+δ_j (the other orientation ordering is harmless if tracked). Suppose for each θ the labeled observed junction angles differ from this reference by at most ε, and actual force balance holds for those angles. Bound ρ uniformly above and below; for the stiffness rate also assume ||ρ−1||_(H^s) bounded for a fixed s>0. Then
```
||γ−1||_(L²) ≤ C ε,       ||ρ−1||_(L²) ≤ C_s ε^(s/(s+2)).
```
Both exponents are sharp for indistinguishability **from the isotropic angle family**, even if one also reads every equal-type triple angle and the full unforced curvature–speed slopes. Not a pairwise reconstruction-rate assertion about arbitrarily perturbed anisotropic reference families. In those families one would need to control composition of orientation shifts beyond the constant-offset Fourier operator used here.

## Bound from actual angle readings

Define R(θ)=Σ_j a_j F(θ+δ_j), the residual at the reference geometry. Because F'=ρ n and ρ is bounded, actual angle deviations ≤ε imply |R|≤Cε. The zeroth energy mode contributes zero by design. Fourier coefficients of F at frequency n+1 are (1−n)γ_n. For each even n≥2, the residual multipliers at frequencies 1+n and 1−n are 2(cosβ−cos((n+1)β)) and 2(cosβ−cos((n−1)β)). Their squared sum is
```
8[cos²β (1−cos(nβ))² + sin²β sin²(nβ)].
```
With fixed 0<β<π/2 this is comparable to |exp(inβ)−1|². Real γ has paired coefficients γ₋ₙ=conj γₙ, and |1±n| is comparable to n. Therefore the squared readout norm controls (and, up to constants, equals) the sum of n²|exp(inβ)−1|² |γ_n|², or of n^(−2)|exp(inβ)−1|² |ρ_n|².

The golden irrational α=(sqrt(5)−1)/2 is badly approximable, and β/(2π)=α/6. Thus |exp(inβ)−1|≥c/n at all nonzero integer n. For a direct proof for the golden α, its quadratic equation implies |α−m/n|≥c/n² by factoring the nonzero integer m²+mn−n² and bounding its other-root factor for m/n close to α. Apply it to 6 m/n when measuring distance of nβ/(2π) to integers. This gives the linear L² energy bound without using stiffness regularity. For stiffness, split at n=N: low frequencies contribute squared norm ≤C N⁴ ε², and the H^s tail contributes O(N^(−2s)). Optimization gives the stated exponent.

## Matching perturbations in the real angle model

Exact upper slopes above did not assume calculating force vectors from a measured noisy specimen; they use a comparison geometry and the angle deviations only. To prove sharpness for actual equilibrium angles, fix small d. Put γ_n^test(θ)=1+d n^(-(s+2))cos(nθ) for n=6 q_j, where q_j are golden-ratio convergent denominators. Their ratios are bounded and |exp(inβ)−1|≤C/n. The stiffness differs by order n^(-s) in L², with bounded H^s norm, positive stiffness, and C² distance of γ from 1 tending to zero. The unperturbed-weight comparison force residual is O(n^(-(s+2))) uniformly in θ by the explicit multipliers. For each central θ there is a unique nearby actual branch with angular deviation at most a uniform constant times this residual. In fact the equilibrium equations in the other two angles have a uniformly invertible 2×2 Jacobian at the strict isotropic triangle; the C²-small energy perturbation keeps its derivative close in a uniform small neighborhood. The quantitative inverse function estimate there compares the zero with the residual at the reference angles. Compactness outside the two isotropic orderings excludes other zeros for these small perturbations. This proves the lower rate for stiffness uniformly along a subsequence with bounded noise-scale ratios and hence at all small error levels by monotonicity. The energy difference is `d n^(-(s+2))`, of the same order as the angle-error budget (or use a fixed harmonic with amplitude proportional to ε). Thus the energy exponent cannot improve either. For all these n divisible by six, the equal-type Herring family is **exactly** unchanged by the previous theorem. Choose M to hold Mρ fixed, so curvature-speed slopes give no extra information. This is geometric ambiguity, not merely a Taylor expansion of the readout.

If β/(2π) is rational, infinitely many even n (also multiples of 6) have exp(inβ)=1, and the same strict-triangle comparison gives exact non-uniqueness for small allowed harmonics. If β/(2π) is exceptionally well approximated, the formula exposes the potential small divisor directly; the stable law above is specifically for the proposed irrational and calibrated weights. A finite set of angles is a different data model from the full rotating family.

Run `python3 check.py | cmp - replay.txt`. The checker verifies the force-symbol identity and golden sequence scales, not a specimen. Absolute scale of energy cannot be determined from angles alone and is fixed by convention. No inference about particular grain statistics, junction drag, real orientation tolerances, or journal ranking is made.
