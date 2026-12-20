# Adaptive Poisson testing cannot beat six scalar reads under bounded error

Author-checked extension of the [optimal fixed readout count](https://github.com/SHIN09-git/microstructure-transport-limits/blob/9323a3c5d47003508253c2c3375eb3e91b9984c3/auxetic-six-spatial-readings/README.md) and the [planar certificate](https://github.com/SHIN09-git/microstructure-transport-limits/blob/92daddf805ba48256d9cfb3aaad1dc101c5fc2a8/auxetic-three-planar-readings/README.md). This is for deterministic adaptive strategies and worst-case absolute error in each scalar Poisson reading. It is not a stochastic noise or finite-fixture model, and does not settle adaptive complexity with exact zero-noise oracle data.

Let d≥2 and q=d(d+1)/2−1, the dimension of trace-free symmetric tensors. An oracle for each ordered perpendicular pair (n,m) returns r=1+ν(n,m) with error at most ε>0. For any deterministic strategy using at most q oracle calls, even with choices depending on earlier answers, the all-zero **reported** transcript is consistent with two SPD compliances: one for which every true |r| is ≤ε, and one for which all tested |r| are ≤ε but some untested r is at least

    η_d = 1/[2d(q+3+2sqrt(q))].

The lower bound is uniform over the strategy, all its directions (including arbitrarily ill-conditioned ones), and ε sufficiently small. In d=3 it applies to every strategy with five or fewer readings. Together with the fixed six-reading upper result this means deterministic adaptivity cannot reduce the count needed for a uniformly shrinking certificate under adversarial positive error. We treat the exact-tensor effective model, not the number of experimental loading runs when each run records multiple strain components.

## Coordinate setup and strategy reduction

For a set of chosen directions put N_i=n_i n_iᵀ, M_i=m_i m_iᵀ, P_i=N_i−I/d, D_i=N_i−M_i. Write A=S(I,I), b(D)=S(I,D) and C for the compliance restricted to trace-free tensors. Then the numerator of r_i is b(D_i)/d+C(P_i,D_i). Simulate the strategy with all readings reported zero, thereby fixing the queries. We will produce two fixed tensors consistent with this whole transcript; the tensors themselves are not changed after any observation.

Take the baseline b=0 and C=t times identity on the trace-free tensors, A=d²(q+2), with t>0 sufficiently small. Its numerator is t for every ordered pair because P_i:D_i=1, so every true r is nonnegative and ≤ε.

## Rank-deficient queries

If the D_i do not span the trace-free tensors, take Q of Frobenius norm one orthogonal to their span. For the second tensor choose the same A, b=0 and C=Q⊗Q+tI, with 0<t≤min(1,ε). For each tested pair the numerator is again t, hence all reports can be zero. Because Q is traceless and unit norm, choose an eigenvector n with |λ_n|≥1/sqrt(d) and a perpendicular eigenvector m with eigenvalue of opposite sign. For D=n nᵀ−m mᵀ one has C(D,D)≥1/d. The two ordered numerators for (n,m) and (m,n) sum to C(D,D), so at least one is ≥1/(2d). Its denominator is ≤q+4, and therefore its share is at least η_d. In particular that ordered pair could not have been tested when ε<η_d.

## Full-rank queries, including nearly dependent ones

Now there are exactly q independent D_i. Use an orthonormal coordinate system for the deviatoric space and let L map D to (D_i:D) indexed by tests. Let σ>0 be its least singular value. Choose

    C = σ² (LᵀL)^(-1),   v_i = P_iᵀ C D_i,   b = −d L^(-1) v.

Then every tested true r is exactly zero. The normalization gives ||C||=1 and ||C Lᵀ||=σ. Since ||P_i||≤1, ||v||≤sqrt(q) σ. Consequently ||b||≤d sqrt(q), and crucially

    bᵀ C^(-1) b = d² ||v||²/σ² ≤ d² q.

Thus the full tensor with A=d²(q+2) is SPD by the Schur complement without taking A large as the design becomes ill-conditioned. Take a unit eigenvector Q of C with eigenvalue one and choose (n,m) from its eigenvectors exactly as in the rank-deficient case. Then C(D,D)≥1/d and one ordered numerator is at least 1/(2d). Its denominator S(N,N)=A/d²+(2/d)b(P)+C(P,P) is at most q+3+2sqrt(q), proving the same gap.

Both alternatives can yield the all-zero data with errors within ε. In the full-rank bad case they require no error at all on tested directions; the rank-deficient case need not permit an exactly all-zero true transcript because a closed cycle of tests might detect positive compliance. A randomized strategy with a fixed unknown specimen is not covered by this deterministic transcript argument.

Run python3 check.py and compare replay.txt. The script verifies the Schur cancellation for increasingly ill-conditioned rational model design matrices and the explicit dimension-three gap range, not a mechanical fixture simulation.
