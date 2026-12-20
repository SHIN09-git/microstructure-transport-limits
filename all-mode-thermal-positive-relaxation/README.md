# When every lateral thermal mode has positive relaxation

Author-checked research note; not peer reviewed.

For an isotropic homogeneous halfspace with fixed positive heat capacity C and scalar frequency-dependent conductivity κ(s), the prescribed flux to collocated surface temperature impedance in mode q≥0 (squared lateral wavenumber) is

    Z_q(s) = 1/sqrt[ κ(s) (Cs+q κ(s)) ].

Assume κ is positive on the positive real axis, analytic and positive real in the open right half-plane, with conjugate symmetry. The square root is fixed by positive s and by the decaying halfspace solution. Then the following are equivalent: (i) Z_q is Stieltjes for every q≥0; (ii) Z_q is Stieltjes for some unbounded sequence of q; (iii) κ extended from positive real s is a nonzero complete Bernstein function (CBF).

If κ is CBF then so is Cs+qκ, and so is their geometric mean: in the upper half-plane the two principal arguments lie in [0,arg s]; average them and use the analytic Pick characterization. Its reciprocal is Stieltjes. Conversely for q_j→∞ on the positive real axis, sqrt(q_j) Z_{q_j}(s)→1/κ(s). The Stieltjes cone is closed under pointwise convergence with finite limit on the positive real axis: normalize representing measures by the weight (1+t)^{-1}, with the constants represented at infinity, use bounded total mass from evaluation at s=1, and weak compactness on [0,∞]. For each s>0 the normalized kernel (1+t)/(s+t) is continuous on this compactification. The limit is Stieltjes and the reciprocal characterization gives κ CBF. Hence if κ is not CBF, passing modes, if any, are bounded in q. This argument uses classical function theory, e.g. [Schilling, Song and Vondraček, chapters 6–7](https://doi.org/10.1515/9783110269338).

## Exact single-frequency sign test

At any calibrated ω>0 where the continuous boundary value κ(iω)=u+iv has u>0, and with no unknown overall phase, the sign of Im Z_q(iω) is the negative of the sign of Cω+2qv. In fact the branches of sqrt κ and sqrt(Cs+qκ) can both be chosen in the right half-plane, so their product is the principal square root of κ(s)(Cs+qκ(s)) at this point. Its imaginary part has the same sign as the imaginary part of its square, which equals u(Cω+2qv). Thus if v<0, Im impedance becomes positive exactly when q>Cω/(−2v), an immediate obstruction to any nonnegative relaxation spectrum. Adding an unknown real contact or multiplying by unknown positive real gain does not change the sign test. If v≥0 this sign obstruction never occurs, which alone is not proof of passing all frequencies.

For the [dual-phase-lag example](../dual-phase-lag-collocated-stieltjes-cutoff/README.md), writing w=τ_q ω and β=τ_T/τ_q<1, the dimensionless threshold of this one reading is a>(1+w²)/(2(1−β)). Its infimum over positive frequencies is strictly larger than the exact full-spectrum cutoff 1/(1+sqrt(1−β))². The interval between those thresholds cautions against equating lack of positive imaginary part with positive relaxation.

These are idealized port results, not material or device tests. The all-modes criterion is a direct application of classical Stieltjes/CBF machinery and a large-mode limit, not a priority claim.

Replay: python3 check.py | cmp - replay.txt (exact rational sign checks on normalized DPL samples).
