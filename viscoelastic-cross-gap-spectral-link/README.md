# Relaxation spectra in different rate gaps are linked by one directional measure

Author-checked research note; not peer reviewed. Quasistatic scalar two-phase mechanics (or the equivalent conductivity problem), fixed known constituent functions. The [directional spectral budget](../viscoelastic-fixed-volume-directional-spectral-budget/README.md) supplies the single geometry measure ν. This note states a cross-gap consequence: separated bands cannot be fitted independently if the two-phase model is correct. It does not assume the body is actually a laminate, and it does not identify the geometry from one experiment.

Let scalar c₁,c₂ be positive relaxed moduli plus positive-amplitude terms s/(s+r_j) at the same ordered rates 0<r₁<⋯<r_k; assume each amplitude in each phase is strictly positive. In each gap (0,r₁),(r₁,r₂),…,(r_{k−1},r_k), each c_i(−λ) is strictly decreasing from a positive value or +∞ to −∞, with one simple zero. If these zeros are different in a given gap, then for t∈(0,1) the mixture

    Q_t(s)=t c₁(s)+(1−t)c₂(s)

has exactly one simple zero s=−λ_j(t) in that gap. The branch λ_j(t) is strictly monotone and maps (0,1) onto the interval between the constituent zeros. If the zeros coincide, there is no extrinsic spectrum from that gap. No further zero occurs above the largest intrinsic rate.

### Weighted pushforward across gaps

On each noncoincident gap the extrinsic effective relaxation measure is the pushforward under λ_j(t) of

    W_j(t) dν(t),     W_j(t)=− c₁(−λ_j(t)) c₂(−λ_j(t)) /
                              [(1−t) λ_j(t) Q_t′(−λ_j(t))],
    0<t<1.

This weight is strictly positive: the local moduli have opposite signs at the mixed zero, and Q_t′>0 for real s away from a constituent pole. The proof is the directional representation as a positive mixture of inner series responses c₁c₂/Q_t with weight dν/(1−t), plus a purely intrinsic phase-2 remainder. For each such rational function the branch pole is simple, has negative residue c₁c₂/Q_t′, and thus contributes the stated positive relaxation weight after division by λ. All other poles are the intrinsic ones or the analogous zeros in the other gaps. Since ∫dν/(1−t)≤1 and the inner moduli have uniformly bounded endpoint energies on the positive real axis, the spectral mixing is justified by nonnegative measures and finite mass. When the constituent zeros coincide, the numerator has a double zero and the denominator only a simple zero, so no extrinsic pole remains. Strict monotonicity of λ_j(t) follows by implicit differentiation; c₁−c₂ does not change sign between the two zeros.

Consequently any one full noncoincident gap's exact extrinsic spectral measure determines ν restricted to (0,1): invert its monotone rate map and divide by the known W_j. This predicts **all** the other extrinsic gap measures, with no new microstructure parameter. The t=0 atom is not seen in these bands (and can be recovered from known f if required). In particular two candidate spectra that pull back to different geometry measures cannot come from a common two-phase specimen under the stated constituent laws. This is an exact consistency condition, not a prescription for recovering a signed spectral distribution from short noisy frequency data. The weights can vanish near a constituent edge and degrade conditioning; only on compact t-subintervals where weights stay bounded above and away from zero is the cross-gap rescaling uniformly conditioned.

### Exact linked poles in a two-rate laminate

Let r=(1,4), both relaxed moduli 1, and amplitudes c₁=(1/3,2), c₂=(1,8/3). An equal series laminate uses t=1/2, with mixed zeros exactly at λ=1/2 and 2. Its extrinsic masses are 16/189 and 1/54, a ratio of 32/7. They arise from the same contrast atom, rather than from two independently assignable features. The relation here is within the classical geometry/constitutive spectral correspondence ([Cherkaev](https://doi.org/10.1098/rsta.2019.0106)).

Replay: python3 check.py | cmp - replay.txt.
