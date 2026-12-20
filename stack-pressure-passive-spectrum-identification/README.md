# A distributed passive relaxation spectrum from integer-harmonic cycle curvature

Author-side checked mathematical model, not independent review, experiment, or priority claim. This extends the [finite cascade curvature inverse](../stack-pressure-harmonic-relaxation-identification/README.md) to a *parallel distribution* of passive linear first-order relaxations, not a cascade or arbitrary phase response. Generalized relaxation spectra and Stieltjes transforms are classical; our question is how squared cycle-harmonic data identify a distributed spectrum and what part of that inverse loses stability.

## Exact spectrum from diagonal curvature

Let the known support interval be 0<a<b, and the unknown rate distribution ν be an arbitrary probability measure on [a,b], including atomic/mixed/singular cases. The passive transfer is K(s)=∫ λ/(λ+s)dν(λ), with normalized DC gain. Let B be the mean second derivative of the downstream phase-dependent local damage at the operating point, B≠0. As in the previous harmonic calculation, opposite-tone curvature at n≥1 gives H_n=B K(i 2πn)K(−i 2πn). Write

    ρ(dλ)=2[∫ μ/(λ+μ)dν(μ)] dν(λ).

This is a probability measure: interchange λ,μ and add the terms μ/(λ+μ) and λ/(λ+μ). The partial fraction identity for 1/[(λ+s)(μ−s)] and exchange symmetry give

    H_n = B ∫ λ²/[λ²+(2πn)²] dρ(λ).

The scalar function F(z)=B∫ λ² z/(1+λ² z)dρ(λ) is analytic near z=0, and these observations specify F at z_n=(2πn)^−2 accumulating there. The identity theorem determines all coefficients B∫λ^(2k)dρ for k≥1. These determine the signed measure Bρ uniquely: divide a continuous function of λ² by λ² (support is bounded below positively), approximate by a polynomial, and multiply back; hence positive-order moments alone determine integrals against all continuous functions. Total mass then gives B and division gives ρ. This does not assert stable analytic continuation, or exact determination from finitely many harmonics.

## A bi-Lipschitz nonlinear change of measure

The map ν↦ρ above is actually one-to-one, onto the probability measures on the same interval, and bi-Lipschitz for Wasserstein W₁ with constants depending only on a,b. Thus the hard step is from measurements to ρ, not from ρ to the physical relaxation spectrum.

For the inverse put m(dλ)=λρ(dλ)/2 and ξ(dλ)=λν(dλ). We need ξ=f m with f>0 and f(λ)∫C(λ,μ) f(μ)dm(μ)=1, C=1/(λ+μ). If ϕ=log f define T_m ϕ(λ)=−log∫ C(λ,μ) exp(ϕ(μ))dm(μ). For two functions the difference of T is the integral of the directional expression −E_{λ,θ}(ϕ−ψ), where each probability E uses density proportional to C(λ,μ)exp((1−θ)ψ+θϕ) against m. At each θ, all these probabilities contain a common sub-probability of mass at least C_min/C_max, obtained by dropping C and multiplying the corresponding normalized measure by this factor. The oscillation of output differences is therefore at most (1−C_min/C_max) times the input oscillation. Fix a point λ_* and iterate Tϕ−Tϕ(λ_*): on continuous functions vanishing there oscillation is a complete norm, so there is a unique normalized fixed point ϕ₀. The true fixed point is ϕ₀+(T_mϕ₀)(λ_*)/2, by T(ϕ+t)=T(ϕ)−t. Then ν(dλ)=exp(ϕ(λ))m(dλ)/λ has mass one: integrating the relation 2m/λ=dρ and symmetrizing yields (ν total)²=1. All statements apply on the whole interval even if the input measure's support is strictly smaller.

For stability, normalized fixed points are uniformly bounded and Lipschitz: outputs T have uniformly bounded slope in λ, since the logarithmic derivative of C in λ is bounded uniformly. For any two input measures ρ₁,ρ₂, T_{m₁}ϕ_{0,2}−T_{m₂}ϕ_{0,2} is bounded in sup norm by C W₁(ρ₁,ρ₂): integrals of the kernel times exp(ϕ₀) and λ/2 use uniformly Lipschitz integrands, and denominators are uniformly positive given the common normalized bounds. Contraction then bounds the normalized fixed-point difference in oscillation by the same order. The correcting constants and hence full f difference in sup norm also obey this bound. In the formula for ν, test against a 1-Lipschitz function with fixed zero at λ_*; the uniformly bounded Lipschitz multipliers f/λ (or f/2 against ρ), and their sup difference, give W₁(ν₁,ν₂)≤C W₁(ρ₁,ρ₂). The forward estimate follows similarly by expanding the difference of the two probability products in the formula for ρ and using the bounded Lipschitz kernel. This is not a claim that the discrete harmonic transform itself has a Lipschitz inverse.

Run python3 check.py and compare with replay.txt. A rational two-atom example checks equivalence of the transfer-product and transformed spectrum, and a Decimal stationary solve illustrates the contraction. The exact uniqueness and bi-Lipschitz bounds are analytical.
