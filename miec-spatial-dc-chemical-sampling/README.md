# Optimal point-count and noise powers for spatial DC chemical readout

Author-checked research note; not peer reviewed. This complements the [instability of one receiver over a finite frequency band](../miec-chemical-finite-band-stability-obstruction/README.md): in the same one-dimensional reduced mixed-conductor model, *scanning the relative chemical potential in space at DC* makes the recovery problem a derivative estimate with polynomial, rather than spectral-continuation, difficulty.

Use the constant known chemical form A=c=1, L=2, Q_L=Q_R=1, matched local end splits a_j=t(x_j at the ends), and assume the weighted mean ionic fraction θ is known. This θ is the steady ionic current share, e.g. obtained by a separately calibrated carrier-selective DC control. Unit total current gives

    v′(x) = θ − t(x)     at DC.

The target fraction t is bounded away from 0,1 and has H¹ seminorm at most M. Use m nonadaptive point values of v with independent locations but deterministic absolute label errors ≤η (no probability model). Then, for fixed sufficiently small M and small η/M, the optimal uniform L² error has order

    M/m + √(Mη)

up to domain-dependent constants. For the lower bounds one may additionally give the observer the exact full electrical impedance. The claim is in this known-form prior; unknown chemical calibration, dimensional material variability and instrument placement error are separate.

### Upper bound from spatial differences

At the ends of every cell of length h, use consecutive point readings to estimate the cell-average fraction by θ minus the measured slope. The true cell mean error from t is at most C M h in L² by the interval Poincaré inequality; the label error gives at most C η/h in L². Choose a uniform or quasiuniform grid with h comparable to max(1/m,√(η/M)), using at most m points. This yields the stated bound. A common additive offset of the spatial probe cancels, but a gain error does not. At η=0 use all points.

### Matching lower bounds

For any fixed m locations, choose a block of N=m+1 high even midpoint Robin modes as in the preceding note. There are at most m linear constraints on the N coefficients requiring the DC chemical perturbation to vanish exactly at all locations: the perturbation is Σ a_n φ_n(x_j)/λ_n. Choose a unit coefficient vector in the nullspace. At small amplitude proportional to M, take the plus and minus block primitives around the same fixed mean and a shared smaller low mode. Their end splits match their own end fractions, positivity and the H¹ bound hold, and they have identical electrical impedances by squared residues and the variance identity. The weighted primitive norm gives L² separation at least c M/N (endpoint contributions are smaller because φ_n satisfies the Robin relation). Thus even noiseless readings at arbitrary fixed locations cannot improve the 1/m power.

For the noise lower bound, instead flip one even mode n with amplitude proportional to M. The two electrical impedances again agree exactly, the bulk L² difference is ≳ M/n, and the DC chemical difference is O(M/n²) **uniformly over the whole spatial interval**, since v for that mode is proportional to φ_n/λ_n. Choose n of order √(M/η) so the observed profiles may coincide within two deterministic error bars. This implies worst-case error at least c√(Mη) even with arbitrarily many locations. Together the two lower bounds give the sum rate up to constants. The spatial lower bound does not claim a result for locations adaptively chosen from the electrical data.

Replay: python3 check.py | cmp - replay.txt. The standard-library check compares the two powers on an exactly scaled rational example; the continuous proof uses the primitive and Robin mode bounds.
