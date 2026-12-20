# Sharp feasible population ranges from exact mixed-boundary diffusion data

Research note, author checked, not peer reviewed. In the [ideal mixed planar DDT model](../mixed-boundary-ddt-factor-four/README.md), an exact spectrum determines the finite signed measure ν=μ_T+D_4μ_B−μ_B, not the two nonnegative populations when their admitted times span a factor four. Here we give a complete, constructive positivity and range test for **given exact ν**, and show why one of the most natural uncertainty endpoints can nevertheless be discontinuous in spectra. Distribution weights are conductance weights in the stated normalization, not particle counts. There is no numerical fit or physical switch experiment.

## 1. Split the time variable into scale orbits

For the supplied time support [a,b], every τ≥a has unique representation τ=4^j t with t∈[a,4a) and j≥0. Ignore base times t>b (they can carry no admitted populations). For each active base time t, define J(t) as the largest integer with 4^J t≤b. Partition the base by this finite set of J values. On a fixed J stratum, push the spectral restrictions at scales j=0,…,J+1 back to the same base t coordinate, giving signed measures ν_j. Data outside the admitted strata/scales cannot arise under the model. The last level J+1 may occur in the effective measure although there are no physical branches at that level. All statements below work for atoms and continuous measures; the half-open base removes duplication at fourfold endpoints.

For this stratum dominate all ν_j by ρ=Σ_j |ν_j|, and write n_j for their signed densities. An admissible decomposition has physical densities t_j,b_j≥0 for j=0,…,J (use capital T for the boundary kernel separately). Such a decomposition cannot hide measure on a ρ-null set: restricted to that set every ν_j is zero, the equations yield b_J=0, and the backwards inequalities b_(j−1)≤b_j for zero data force every b_j and then every t_j zero. Thus passing to densities loses nothing. Write b_(−1)=0; the exact linear equations are
```
n_j=t_j+b_(j−1)−b_j (j=0,…,J),       n_(J+1)=b_J.
```
In particular all suffix sums
```
S_k=Σ_(j=k)^(J+1) n_j,    k=0,…,J+1
```
must be nonnegative, since for k≤J they equal the transmissive populations at levels k,…,J plus b_(k−1). These are both **necessary and sufficient**: choose `b_j^max=S_(j+1)`, `t_0=S_0`, and t_j=0 for j>0. These satisfy all equations and produce nonnegative measures on reinsertion of the base scales.

## 2. Sharp componentwise and total blocking bounds

In fact `b_j≤S_(j+1)=b_j^max` for every feasible model (again by telescoping and nonnegative later transmissive populations). At the other extreme, for j<J define recursively
```
b_(−1)^min=0,
b_j^min=max(0,b_(j−1)^min−n_j),
```
and at j=J put the forced value `b_J^min=n_(J+1)`. Any feasible model dominates this vector, by induction. The minimum vector is itself feasible. Indeed the recurrence is exactly the necessary constraint at each early level, and the forced final value is at least the unforced recurrence floor at level J because all suffix sums are nonnegative. To see this explicitly the unforced floor at j is the maximum of zero and the negatives of each partial suffix n_k+…+n_j, k≤j, found by expanding the recurrence; the final suffix bounds that maximum by n_(J+1). Define t_j from the equations to finish the construction.

These formulas simultaneously attain all lower or upper componentwise blocking masses, including after integration on any base subset. Thus the sharp total blocking-weight interval is the sum of the density integrals of b^min and b^max across the scales and strata. Every intermediary total is possible by convex mixture of the two positive decompositions. Additional physical constraints, for example fixed subpopulation weight fractions or independently known detailed time distributions, can shrink this range and are not imposed in this theorem. This diagnostic uses exact decoded ν, not sampled impedance residuals.

## 3. Why the minimal blocking weight is not a continuous spectral feature

Even with atomless bounded smooth densities, arbitrarily small changes in an entire finite frequency band can change the minimal feasible blocking weight by a fixed amount. Assume b>4a. Choose a compact small interval inside the base scales t∈(a,min(4a,b/4)), and nonzero nonnegative smooth bump w symmetric about its center t_*. Consider the positive models with base populations
```
μ_B,N(t)=w(t)[1+sin(N(t−t_*))],
μ_T,N(t)=w(t)[1−sin(N(t−t_0))],
```
and no other levels. Their exact effective measure has low level `−2w sin(N(t−t_0))` and high level `D_4 μ_B,N`. On every compact nonnegative-frequency window the corresponding spectra converge uniformly to the spectrum of `ν_*=D_4(w dt)`: each oscillatory integral with the smooth kernel and bump is O(1/N) by integration by parts, uniformly over that interval. Both true prototype populations have equal constant total weight by symmetry, but the set of admissible inverse explanations in the diagnostic is not given their true weights.

For ν_* a pure transmissive interpretation is feasible, so its minimal blocking weight is zero. For ν_N every explanation must assign at least the mass of the negative part of the low-level signed density to blocking at that base level. This is true simply because n_0=t_0−b_0, and also follows from the recurrence. This lower mass tends to `(2/π)∫ w`, equivalently the positive-part mean of 2 sin against the bump, by elementary periodic averaging. Hence exact-data minimal blocking mass is not a uniformly stable readout of spectra, **even though the total admittance curves themselves converge uniformly on the measured band**. The densities' derivatives are not uniformly bounded; the claim does not exclude stability with a stronger spatial smoothness or separation prior.

## Replay

Run `python3 check.py | cmp - replay.txt`. The exact integer checker compares the two extremal recursions and suffix compatibility with exhaustive feasible decompositions on finite scale chains; the continuum formulas and spectral instability follow from the analytic arguments above.
