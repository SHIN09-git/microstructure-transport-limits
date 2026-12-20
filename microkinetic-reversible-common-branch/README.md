# A thermodynamically driven reversible cycle can still hide its order from steady current

Author-checked ideal microkinetic model, not independently reviewed or measured. Extends the [irreversible cycle](https://github.com/SHIN09-git/microstructure-transport-limits/blob/7e0ba0d852d958f253c95ebe3a90a450dbdf3178/microkinetic-cycle-order/README.md) and its [bounded-frequency result](https://github.com/SHIN09-git/microstructure-transport-limits/blob/f1e870fc779b1b89d0e8c470120da4fb9275d003/microkinetic-bounded-frequency/README.md) to a specific bidirectional family. Motivated by experimental and modeling work on pre-equilibria and reversibility (e.g. [Gibson et al.](https://doi.org/10.1007/s10008-026-06564-6)); this is not a generic detailed-balance inverse theorem or a fit to their mechanism.

At state i assume forward exit to next has rate a_i=A_i exp(β_i u), while backward exit to prev has rate ρ(u)a_i(u) with the **same common branching ratio for every source state**, ρ(u)=ρ₀ exp(−γu)>0 known, γ>0. Every forward/backward step counts a common charge with sign +/−, and there is a fixed unknown common gain c. The product of forward/backward *bond* ratios around the cycle is ρ^(−n), so the total affinity is −n log ρ, with equilibrium at ρ=1. One may equivalently know γ and an independently determined equilibrium bias to calibrate ρ₀. The special source-state branching law is stronger than fixing total affinity; it is essential to the sufficiency proof below. Tests for normalized admittance avoid ρ=1.

Assume the β_i are distinct and the two sets {β_i} and {β_i−γ} are disjoint. If e.g. the slope spread is smaller than γ, disjointness is automatic. Then the full steady current still determines only the multiset of (cA_i,β_i), not their order. A first normalized dispersive coefficient at any 2n distinct biases determines both the directed cycle and c. Alternatively, n strictly positive AC frequencies at each such bias yield exact identification with an arbitrary ideal parallel capacitance per bias as before. These are sufficient schedules, not validated detector or parameter-estimation protocols.

## Exact reduction

The steady fractions are p_i=j₀/a_i with j₀=(Σ a_i^(-1))^(-1): forward exits all have flux j₀ and backward exits all have flux ρj₀, so incoming and outgoing total balance at every state. Hence I_ss=c n j₀(1−ρ). The corrected inverse steady response (1−ρ)/I_ss=(Σ a_i^(-1))/(c n) is exactly the irreversible inverse exponential sum. Thus even a full reversible DC trace, with known common ratio and gains not assigned to positions, cannot distinguish circular orders.

Let δs_i=a_i δp_i+j₀β_i δu perturb the *forward* exit rate times occupancy, and normalize v_i=δs_i/(j₀δu). Terms with ρ' cancel in the state equation because every steady forward exit has the same j₀. At complex frequency z,

    z(v_i−β_i)= a_i[v_prev(i)+ρ v_next(i)−(1+ρ)v_i].

The measured normalized faradaic admittance equals Σ v_i−nρ'/(1−ρ), where the extra term is an instantaneous direct contribution from the change in forward-minus-backward charge. Its z⁻¹ coefficient is

    C₁(u) = Σ A_i exp(β_i u)(β_prev(i)−β_i)
           + ρ₀ Σ A_i exp((β_i−γ)u)(β_next(i)−β_i).

All exponents are known and distinct, so the two sums can be separated from 2n exact biases by the elementary zero-count for real exponential sums. The first group identifies c and the predecessor permutation by the norm constraint of the previous note. The second independently provides a successor assignment; this must be the inverse permutation and gives an exact consistency check. This argument gives no guarantee at exponent resonance or if the source branching proportionality is unknown.

The finite-frequency substitution follows the earlier polynomial degree argument. The matrix for the displayed state relaxation is a row-sum zero irreducible generator up to the orientation convention. At any nonzero imaginary frequency, pick a maximal modulus coordinate: |z+(1+ρ)a_i|>(1+ρ)a_i excludes a nontrivial nullvector. The zero factor of det cancels the explicit z in v=z(zI−M)^(-1)β, so the normalized faradaic transfer still has denominator and numerator degrees at most n−1 (including the direct known term). Comparing two rational transfers plus ideal parallel capacitive slopes yields polynomial degree ≤2n−1, hence identity if they match at n positive frequencies and their conjugates. Projection of the measured raw admittance onto the orthogonal complement of the frequency vector still removes capacitance without assuming it is small.

On compact classes with positive gain, bounded rates, β spacing and separation from resonance, and biases bounded away from reversal, the fixed-schedule inverse is conditionally Lipschitz by the same DC Jacobian argument and AC gain derivative test. In particular, the AC derivative in c cannot be projectively invisible at all sample points: identity in frequency would force every sampled C₁ derivative to vanish, while the first exponential group alone is nontrivial and the total has at most 2n−1 distinct zeros. This does not uniformize a physical near-equilibrium experiment where normalizing by net current may be poorly conditioned.

## Thermodynamic scope and replay

The model enforces a known cycle affinity and detailed balance at ρ=1; it does not enforce any particular microscopic energy-barrier parametrization beyond the stated rates. A multichannel or interaction-rich mechanism cannot be rejected or identified solely from this finite family result. The useful distinction here is that reversibility does not automatically remove order ambiguity in DC, but it can give a second independent phase-sensitive check through the shifted slope group.

Run python3 check.py and compare replay.txt. It verifies exact DC equality, bond affinity product, and separated forward and reverse coefficient assignment in one reversible three-stage example. No laboratory spectrum is used.
