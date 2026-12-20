# Variable electrode contact in a gapless layered slab: a third-order correction

Author-side checked stage theorem; no independent review or laboratory validation. This extends the [uniform-contact gapless complete-electrode reconstruction](../layer-depth-gapless-cem-harmonic-calibration/README.md) to arbitrary bounded **cellwise constant** contact impedances. It no longer promises exponential error: the explicit Schur correction permits **O(ε+N⁻³)** fixed-mode gain recovery with the same finite pattern family, and O(ε+N⁻²) RMS reconstruction of individual contact values. Compare the general electrode/continuum approximation of [Hyvönen](https://doi.org/10.1137/S0036139903423303) and the more directly contact-oriented [Demidenko et al.](https://doi.org/10.1109/TBME.2011.2125790). The scope here is full-coverage, grounded, laterally layered, calibrated, scalar, and has a known-depth constant top collar of unknown strength.

## Exact Schur identity and expansion

On the periodic top boundary let P be the orthogonal cell-average projection, Q=1−P, T the contact-free Neumann-to-Dirichlet map, and c multiplication by the contact coefficient, with known bounds 0<c_min≤c_j≤c_max, constant on each cell. Consequently c commutes with P and Q. The electrode law is U=(T+c)j, QU=0, Pj=f; only f is driven. Eliminating Qj gives the exact electrode map
C_N = PcP+PTP−PTQ (Q(T+c)Q)⁻¹ QTP,
where the inverse acts on the Q-subspace. The correction to the additive approximation is negative semidefinite. The cell Poincaré estimate ||Qv||₂≤C N⁻¹||v'||₂ and the Fourier symbol bound |m| Z(κ|m|)≤C give ||QT|| ≤C/N (the constant Fourier mode has zero derivative). Thus ||QTQ||,||QTP||≤C/N. Positivity implies ||(Q(T+c)Q)⁻¹||≤1/c_min; the resolvent identity gives its difference from c⁻¹ on Q of order 1/N. Therefore uniformly over arbitrary cellwise variation,
C_N = PcP+PTP−PTQ c⁻¹ QTP+O_op(N⁻³).
No small spatial variation or smoothness of c_j is used. The condition that c be constant on each footprint is required; otherwise QcP need not vanish.

Use unit-norm cell patterns f_n with value exp(in θ_j) on cell j. Real and imaginary components require separate real drive patterns except Nyquist. Because T commutes with cell shifts, PTP f_n=λ_n f_n, and Q T f_n is in the same shift class. Its pointwise squared magnitude has equal average on every cell. Hence the leading correction in each measured modal aggregate ⟨f_n,C_N f_n⟩ equals
−⟨Q T f_n,c⁻¹ Q T f_n⟩ = −R_c ||Q T f_n||²,
where R_c=(1/N)∑1/c_j. This harmonic *contact statistic* is distinct from the arithmetic mean c̄ of the additive term.

## Observable high and low leading corrections

Use N≥8 divisible by 4, s=n/N in {1/2,1/4} for the high modes. Put H=(κN√a)⁻¹ for the unknown constant top coefficient a, with fixed positive prior bounds. The aliases have weights p_ℓ=sin²(πs)/(π²|ℓ+s|²); put x_ℓ=1/|ℓ+s|, J_s=∑p_ℓ x_ℓ, Γ_s=∑p_ℓ x_ℓ²−J_s². Parseval and PTP f_n=λ_n f_n give ||QT f_n||²=∑p_ℓ Z(κN|ℓ+s|)²−λ_n². The collar reflection estimate replaces every such Z by H x_ℓ with error O(N⁻¹ exp(−C N)). Hence each measured high scalar is
M_s = c̄+H J_s − R_c H² Γ_s + O(N⁻³+ε).
The exponential terms have been absorbed into the polynomial remainder under the fixed collar bounds. The exact ratio J_(1/4)=2J_(1/2)>0, established in the [Nyquist and quarter alias note](../layer-depth-variable-contact-cell-readout/README.md), makes the leading two-by-two inversion uniformly stable.

For the low mode n=1 write Z=Z(κ), p₀=sinc²(π/N), B_N the known cube sum of nonfundamental indices 1+ℓN. The leading additive gain is c̄+p₀[Z+N H B_N], up to exponentially small alias remainder. To compute the leading Schur term, the Fourier expansion gives
QT f_1 = √p₀ Z Q(e^(iθ)) + O_{L²}(N⁻²).
Indeed the total nonfundamental input L² norm is O(N⁻¹) and its T-symbol is O(N⁻¹). Since ||Q(e^(iθ))||²=1−p₀=O(N⁻²), the Schur term is −R_c p₀(1−p₀)Z²+O(N⁻³). Thus the low scalar obeys
M_low = c̄+p₀[Z+N H B_N]−R_c p₀(1−p₀) Z²+O(N⁻³+ε).
All errors here refer to deterministic absolute noise ε on each real electrode-voltage read and the known bounded patterns; averaging unit-norm pattern responses does not introduce an N-dependent noise factor.

## Concrete stable estimator

1. Ignore the high corrections temporarily and invert the two affine high equations for estimates of c̄,H with O(ε+N⁻²) error. Clip H to its known O(N⁻¹) interval.
2. From the real alternating pattern's **full** electrode-voltage vector, demodulate by its ±1 entries and subtract its cell mean. In the additive model this gives c_j−c̄ exactly. The true Schur correction has RMS ≤C N⁻², so now combining the early mean and clipping to [c_min,c_max] gives the contact vector to O(ε+N⁻²) RMS. Its reciprocal average estimates R_c at that same order by Lipschitz continuity and Cauchy–Schwarz.
3. Add back Ĥ² Γ_s R̂_c to each of the two high readings; the use of clipped H and the reciprocal-average estimate costs O(ε+N⁻³). Invert again for c̄,H with O(ε+N⁻³) error. The early additive estimate of Z from the low equation is O(ε+N⁻²) accurate; clip it to a known bounded gain interval.
4. Add back p₀(1−p₀) Ẑ² R̂_c to the low reading and use the refined c̄,H. Since p₀ is bounded below and 1−p₀=O(N⁻²), the resulting Z error is O(ε+N⁻³). There is no division by a vanishing electrode contact-variation amplitude, and no positive lower bound for that variation itself is assumed.

The order is a sufficient correction, not a minimax optimality claim. These estimates are fixed spatial-mode gains, not conductivity profile error without a separate stable inverse; not for physical gaps, within-cell heterogeneous contact, lateral structure, or uncalibrated pattern and electrode placement. In particular this does not make the step-current exact-deviation formula valid for the full nonlinear boundary feedback.

Run `python3 check.py | cmp - replay.txt` for a rational small-block Schur example with a nontrivial Q coupling and explicit third-order residual scaling. It is not a laboratory replay or a numerical test of the infinite-dimensional boundary map.
