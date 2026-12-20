# Controlled chemical feedback turns electrical impedance into a cross readout

Author-checked research note; not peer reviewed. This is an exact inverse identity in the [heterogeneous two-rail model](../heterogeneous-miec-chemical-dispersion-variance/README.md). It describes an ideal switchable shunt in the relative-rail chemical channel, not a proposal to change a real cell without independently verifying selectivity and invariance.

Let A_s be the coercive chemical form a₀+s c of the model, F the electrical forcing functional, and G the local chemical functional v↦v(x*) (an endpoint is allowed). Its baseline electrical excess is Fᵀ A_s^{-1}F and the desired chemical cross and self readouts are

    L(s)=Gᵀ A_s^{-1}F,     m(s)=Gᵀ A_s^{-1}G.

Suppose the experiment can add a calibrated nonnegative shunt γ G Gᵀ to the chemical form while the forcing F, ordinary ohmic baseline and chemical storage stay unchanged. This couples only the relative rail channel and does not inject a net direct current into the external terminal. Denote the resulting electrical impedance Z_γ.

### An exact electrical-only inversion

Rank-one resolvent algebra gives

    Δ_γ(s) = Z₀(s)−Z_γ(s) = γ L(s)²/[1+γ m(s)].

Indeed solve u_γ=A_s^{-1}F−γ G(u_γ) A_s^{-1}G and apply G to determine G(u_γ). Pairing with F yields the equation by reciprocity. The square is **analytic**, not the absolute square; on the positive real Laplace axis all its quantities are real. The argument extends to complex s in the common resolvent domain of the passive forms.

When L is not identically zero, baseline plus two distinct positive γ values recover both L(s)² and m(s): at each frequency with nonzero difference, the graph

    1/Δ_γ = (1/L²)(1/γ) + m/L²

is a line with two exact observations. The ratio of intercept to slope is m, and inverse slope is L². Isolated zeros of the cross function are filled in by analytic continuation; no inversion-by-zero is implied. One shunt setting suffices if m is independently known. Exact analytic L² fixes L up to a *single global sign*: two analytic roots of the same square agree up to a constant choice of sign on a connected domain. One calibrated sign observation fixes that ambiguity. This is not a phase-retrieval claim from |L|².

In the known one-dimensional operator setting with a generic G as in the [modal sign note](../miec-spatial-electrical-spectral-signs/README.md), L recovers the signed spectral forcing coefficients up to that global sign. In particular any endpoint G is cyclic for a regular separated Robin problem: a nonzero eigenfunction with zero endpoint value would also have zero derivative there, contradicting uniqueness of the second-order equation. If F=0 the baseline was chemically blind and changing the shunt still reveals no signal. If material parameters are unknown, the recoverable m is a boundary Green function, not by itself a proof that all raw conductivity and capacitance fields are uniquely identified.

### Scope

A shunt added to the shared external port is not the intervention above, and a contact change that also changes the ionic/electronic drive split need not keep F fixed. The spectral differences are quadratic near L=0, so exact recovery can be noisy even if a direct chemical sensor would resolve a sign linearly. Real redox interfacial kinetics or a capacitive shunt require their own forward model or calibration. No experimental validation is claimed.

Replay: python3 check.py | cmp - replay.txt (an exact passive three-node form and two controlled gains).
