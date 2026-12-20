# Recovering integrated spinodal matrices despite time ordering: long waves and reversed schedules

Research draft, author checked; no independent review or experiment.

[Passive matrix covariances](https://github.com/SHIN09-git/microstructure-transport-limits/tree/8bed78599ec3b6f5d5599d7ccfbfa59dcaf08b63/spinodal-passive-matrix-ordering) identify time-ordered propagators and trace integrals, but fitting two finite nonzero wave numbers can assign incorrect constitutive averages. Here controlled access to **long waves** recovers the full matrix integrals with one of two extra assumptions: a common calibrated self-adjoint metric throughout the schedule, or the ability to realize the reversed material schedule. Reversing the schedule means applying the coefficients in reverse temporal order, **not** reversing a measured diffusive movie. A phase-field experiment that cannot reproduce that path does not satisfy the second method.

## Exact small-wave-number identification

Let p=|q|², and consider a finite prescribed time window [0,T] with vector generator L_p(t)=−pB(t)−p²A(t). Assume bounded matrices and calibrated common species coordinates across p. Passive cross-matrix ratios or a full input experiment give Φ(p) for sufficiently small p>0, or the same known fixed similarity across modes. For the extra reversed test use temporally reversed coefficient paths B(T−t),A(T−t) in the same coordinates. Write `bar B=∫ B dt`, `bar A=∫ A dt`. At p=0 the propagator is I. The local analytic log has expansion
```
ℒ(p)=log Φ(p)
     = −p bar B
       + p²[−bar A+(1/2)∫_(t>u)[B(t),B(u)] du dt] + O(p³).
```
This follows by parameter Taylor expansion of the ordered integral and of log, without a small-time assumption for T. The term −p²A contributes at second order directly; mixed commutators involving A are higher order. The trace calculation in the linked note is the special case that eliminates the commutator by taking the trace.

- If a known **constant** SPD metric S symmetrizes both A(t),B(t) for all t, use adjoint X^†=S⁻¹Xᵀ S. Averaged A is self-adjoint and the B commutator is skew-adjoint, so the S-self-adjoint part of the second Taylor coefficient is −bar A. The first coefficient already gives −bar B. This can apply to a fixed mobility metric under varying Hessian or gradient energies; it does not follow merely from a different instantaneous Onsager metric at each t.
- Without a common metric, reverse the quench path. The second-order commutator changes sign by exchanging the earlier and later time coordinates; bar A and bar B stay the same. The second coefficient of [ℒ_forward+ℒ_reverse]/2 is −bar A. No commutation of the matrix logs is needed. Comparable sensor mapping in the two experiments is essential; an uncontrolled relative species mixing can itself confound this cancellation.

Only time integrals are claimed, not the full coefficient paths or their decomposition into mobility, Hessian and gradient matrices. Access to arbitrarily small p may require large spatial windows and signed multichannel amplitudes; finite nonzero wave numbers alone still face the preceding no-go.

## Noisy long-wave curves: a near-Lipschitz upper bound without numerical second differences

Suppose solved population transfer matrices are reported with deterministic sup perturbation δ on a fixed small real interval 0<p≤p_max. Uniform bounded generators over a fixed T imply a common complex disk |p|<R, R>p_max, on which Φ(p) is holomorphic and within fixed operator-norm distance <1 from the identity. This is achieved simply by choosing p_max small enough and a slightly larger R, using `||Φ(p)−I||≤exp[T(|p|sup||B||+|p|²sup||A||)]−1`. The logarithm is then bounded and analytic there, and on the real interval it is Lipschitz in the measured matrix. Choose two feasible paths consistent with the data and work with their log difference entrywise. Its sup norm on the real interval is O(δ). Its degree-n Taylor truncation about zero differs uniformly there by O(ρ^(−n)) for some fixed ρ>1, by the complex-disk bound. It has exactly the same first and second derivatives at zero as the whole log, for n≥2.

The polynomial Markov inequality on a fixed real interval bounds the first derivative at its endpoint by C n² times the polynomial sup norm, and the second by C n⁴ times it (apply the first-order inequality twice). Thus choosing n≈log(1/δ) proves a feasible-set diameter bound
```
bar B uncertainty = O(δ log²(1/δ)),
bar A uncertainty = O(δ log⁴(1/δ))
```
after the metric or forward/reverse cancellation above. Unlike one finite-difference stencil this uses the uniformly analytic feasible curve. It is an **upper bound**, not a sharp rate for all constitutive laws. The continuum of long-wave observations, common coefficient bound, known gain normalization, and access down to p≈0 are substantive. A finite experiment with an unknown Nyquist floor, missing low modes, or model-law violations is not covered by the bound. If only |det Φ| is accessible, trace integration from the linked result remains exact without this procedure; it does not recover the matrix information.

Run `python3 check.py | cmp - replay.txt` with SymPy for the exact noncommuting two-step Taylor coefficient, metric projection and reversal. The model is mathematical and intended as an experiment-design distinction, not as thermal-process validation or a journal ranking.
