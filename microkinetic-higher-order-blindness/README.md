# Any finite order of nonlinear spectroscopy can be blind in a reversible Markov model

Author-checked mathematical continuation of the [six-state linear counterexample](https://github.com/SHIN09-git/microstructure-transport-limits/blob/ee73321ae83fcb110547f327f7cd3ba3998f5437/microkinetic-linear-hidden-nonlinear/README.md). This is an abstract control/specification obstruction, not a fitted spectrum or a claim about elementary charge accounting. Internal transitions obey detailed balance at every fixed bias; a positive **marked** product event can be counted without changing the retained state. The construction intentionally leaves the narrow unicyclic class where prior identifiability statements hold.

For any m≥1 there is a pair of reversible (m+2)-state control-dependent Markov generators with the same unique equilibrium curve, identical full-state responses through input perturbation order m to arbitrary bounded waveforms around any fixed bias, but different responses at order m+1. A single finite step also separates them, and a simple positive mark readout separates the first differing harmonic. The state count m+2 is minimal **within comparison to the rank-one reset baseline and full-state pulse Taylor data at every bias**, not a general minimal hidden kinetics theorem.

## Model

Set p=m+1; states are i=0,…,p and bias u ranges in [1,2]. Let

    π_i(u)=u^i/Z(u),    Z=Σ_(i=0)^p u^i,
    L_i(u)=binom(p,i)(−u)^(p−i),    g_i=π_i L_i.

Then L(u)ᵀπ(v)=(v−u)^p/Z(v), so L annihilates π and its first m derivatives at the coincident bias. Use column generators
    Q₀(u)=π(u)1ᵀ−I,      Qκ(u)=Q₀(u)+κ g(u) L(u)ᵀ,
with 0<κ≤(1/2)3^(−2p). Since Σg_i=0, columns sum to zero. For i≠j the new entry is π_i(1+κ L_i L_j)≥π_i/2 (use |L_i|≤3^p), hence irreducible. Also \(Qκ\operatorname{diag}π\) is symmetric; the perturbation is \(\kappa g gᵀ\) in those coordinates. Both stationary laws are π. For an optional marked output take positive mark intensities 2+1_(i=p); this reads the final-state probability plus a constant, with no extra contribution to state dynamics.

## Blindness through order m for arbitrary time dependence

For the reset baseline and any bounded waveform u(t), with initiation at π(u_start), the full occupancy is

    X₀(t)=exp(−t)π(u_start)+∫₀ᵗ exp(−(t−s))π(u(s)) ds.

Applying L(u(t)) turns this into exponential averaging of the signed p-th powers of the bias differences divided by Z of the past bias. If waveform and initial bias lie within amplitude a of a common bias, the forcing \(\kappa g LᵀX₀\) is uniformly O(a^p). The difference Xκ−X₀ obeys the time-dependent Qκ evolution with exactly this forcing, and forcing has zero total mass. The evolution is uniformly exponentially contractive on that subspace: off-diagonal entries bounded below by fixed η>0 allow splitting off the reset-to-uniform generator of rate (p+1)η; the remainder is a Markov generator, and its propagator is an L¹ contraction (the reset acts by a scalar on the zero-sum space). Hence sup_t ||Xκ−X₀||₁=O(a^p). For perturbations with amplitude as a scalar expansion parameter at any finite observation time, analyticity of the ODE gives equality of all coefficients of order ≤p−1=m, for every waveform for which the expansion is defined. The uniform estimate additionally rules out waiting longer to amplify a lower-order discrepancy.

For a finite step v→u, the initial derivative of the state difference is exactly κ g(u) (v−u)^p/Z(v), nonzero for v≠u; its final coordinate is nonzero because g_p=π_p>0. The models therefore differ at the first available order, not only at some higher unknown order.

## First differing harmonic

In the settled formal complex drive u+a exp(zt), with z=iΩ and Ω≠0, the leading forcing difference is

    κ g · a^p exp(p zt) J_p(z)/Z(u),
    J_p(z)=∫₀^∞ exp(−s)[exp(−zs)−1]^p ds
          =(−1)^p p! z^p / ∏_(j=1)^p(1+jz).

The integral identity follows from the binomial finite difference, or the beta integral for positive real z and analytic continuation. All lower order differential states are zero, so at order p the harmonic state difference is this forcing amplitude multiplied by (p z I−Qκ(u))^(-1). On g the generator eigenvalue is −1+κΣπ_i L_i² in [−1,−1/2], so the harmonic is nonzero, and the final-state mark readout retains it. A real sinusoidal drive has the corresponding highest harmonic with its usual amplitude factor. The result does not imply that high-order harmonics retain a detectable amplitude under realistic noise; the construction may have a very small margin for large p.

## Minimality in the specified reset/full-state pulse class

Let two analytic generators share stationary curve π(u), with one equal to the rate-one reset baseline. Let W be the real linear span of all π(u) and r=dim W. If their full-state initial slopes after every small step v→u agree through Taylor order m in v−u, the generator difference H(u) annihilates π^(j)(u) for j≤m. The analyticity of π implies that its first r derivatives (orders 0 through r−1) span W at some open set of u: in any basis of W its component functions are linearly independent analytic functions, whose Wronskian is not identically zero. If r≤m+1, H therefore annihilates W there, and everywhere by analyticity. But the reset dynamics preserve W under all controls, so the comparison generator also agrees on W and every equilibrium-initialized waveform is indistinguishable at every order. Thus nonlinear distinction in this comparison class requires at least r=m+2 states. The explicit polynomial-equilibrium example achieves that count. We do not claim minimality for general generators or a scalar-only readout.

Run python3 check.py and compare replay.txt for exact reversible generators, pulse forcing and finite-difference identities for several orders. This is not a proposed real nonlinear spectroscopy calibration.
