# Measurement lag and the detectability of a reversible kinetic edge

Author-checked continuation of the [optimal charge moment order](https://github.com/SHIN09-git/microstructure-transport-limits/blob/a0a3170a482ce3be1c1bb05e5f47781d36679ee1/microkinetic-optimal-charge-moment-order/README.md), not independently reviewed or measured. This note separates exact identifiability from noise sensitivity. The noise is deterministic matrix error after converting charge moments with **known** distinct levels and known equilibrium probabilities, not a count-sampling or electronics-noise model.

Let L be the symmetric conjugate of the reversible generator, so spectrum(L)⊂[−M,0]. At any chosen positive lag t one observes K_t=exp(tL) with spectral norm error at most η. With lag chosen of order 1/M, uniformly recover L to error O(Mη); this order is optimal even if every lag can be observed. An exact path-versus-triangle pair demonstrates that a missing edge cannot be certified if its possible strength is only of order Mη. A simple two-sided adaptive lag search finds a near-optimal scale without prior M, if the permitted lag range includes that scale.

## From moments to semigroup error

Let V contain powers of the known charge levels through degree n−1, let D=diag(π), and write R=D^(1/2)V. Then the two-time moment matrix is C_t=Rᵀ K_t R, using the same backward-semigroup convention as the parent. An operator norm moment-data error ε implies η≤||R^(-1)||² ε after this change of basis. It can be amplified substantially when charge levels are close or some states are rare. The lag theorem starts **after** that conversion; errors of π or charge assignment are not included.

## Upper bound and lag choice

Symmetrize the observed matrix and clip its spectrum to [exp(−Mt),1] when M is a known upper rate. Clipping moves the observation by at most η in operator norm, by Weyl’s eigenvalue bound; thus the clipped estimate differs from K_t by at most 2η. For positive definite X,Y with eigenvalues ≥a, the resolvent integral for the logarithm gives

    ||log X−log Y|| ≤ ||X−Y|| ∫₀^∞(a+s)^(-2) ds = ||X−Y||/a.

Consequently the generator estimate is within 2η exp(Mt)/t. Taking t=1/M gives 2e Mη, where e is the exponential constant. In arbitrary units for the reversible generator before conjugation, individual rates transform with the known equilibrium weight ratios. Presence/absence of an edge is the same in the two representations, so thresholding symmetric off-diagonals is valid when every present symmetric edge has a known gap larger than twice the bound.

For an unknown positive actual maximum M=||L||, start at any t₀>0 and inspect the smallest eigenvalue of the symmetrized observation, assuming η≤1/20. Double t if it exceeds 3/4 and halve t if it falls below 1/4; otherwise accept. The true smallest eigenvalue is exp(−Mt). A doubling from >3/4 has previous truth >0.70 and new truth >0.49, so it cannot overshoot below the lower acceptance threshold even with error. A halving from <1/4 has new truth <sqrt(0.30), so it cannot overshoot above the upper threshold. Hence this terminates in O(1+|log₂(M t₀)|) observations with true smallest eigenvalue in [1/5,4/5] and t comparable to 1/M. Clipping to [1/5,1] and using the same logarithm estimate gives O(Mη). The allowed lag range and accuracy may not in fact be uniform in a physical system; no practical time-resolution guarantee is implied.

## Lower bound even with continuous lag coverage

Take three states with known uniform equilibrium. In model 0, edges 0–2 and 1–2 have the same rate b=M/3 and edge 0–1 is absent. In model 1 add rate a on edge 0–1, keeping the other rates. For a≤b both have maximal relaxation M. In the common orthogonal basis 1, (1,−1,0), (1,1,−2), their symmetric generators have eigenvalues respectively (0,−b,−3b) and (0,−b−2a,−3b). Their semigroup distance at every t is exactly

    exp(−bt)[1−exp(−2at)] ≤ 2at exp(−bt) ≤ 2a/(e b).

With a=bη (say η≤1/10), the midpoint matrices form a valid indistinguishable observation for either model within η, at *all* lags. The generators differ by 2a=2Mη/3, so no estimator can have uniformly smaller order error, and the missing bond cannot be resolved at this scale. The argument also applies to the subset of moment data obtained by converting these midpoint matrices back, with corresponding transformed noise norms. This is an information-theoretic gap in the stated deterministic model, not a claim about statistical averaging of independent observations.

Run python3 check.py and compare replay.txt. The exact checks verify the shared eigenvectors, the absent/present edge, and the lag threshold inequalities used in the argument.
