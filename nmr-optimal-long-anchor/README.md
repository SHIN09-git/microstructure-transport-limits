# Optimal amplitude-limited long anchoring for the spectral-gap NMR error envelope

Research draft, author self-checked; no independent review, instrument data or waveform implementation. [Demberg et al.](https://doi.org/10.1103/PhysRevE.95.022404) report that the finite long anchor can blur a triangular-pore image; the current [phantom timing replay](../nmr-equilateral-phantom-fft-replay/README.md) quantifies other timing effects independently. The result here chooses an ideal normalized long-phase weight under an amplitude cap and an independently known diffusion spectral gap. It optimizes a worst-case **covariance envelope**, not the actual response of any particular pore or a full MRI pulse sequence with slew-rate and refocusing constraints.

**Model.** During time [0,T] accumulate the weighted position Y=∫w(t)X_t dt, with w≥0, ∫w=1, and w≤W with WT≥1. X_t is stationary reflected diffusion in a pore with centroid c. If the generator's first positive decay eigenvalue is at least γ (diffusivity times the spatial Neumann gap), the directional position covariance normalized by its variance is a positive mixture of exp(−λ|t−s|) with λ≥γ. Thus the centroid-estimate variance is controlled by the spectral-gap envelope
   
     E_γ(w) = ∫∫ w(t)w(s) exp(−γ|t−s|) dt ds.

This envelope is worst-case exact over all positive spectral measures above γ (one mode at γ attains it), not necessarily over actual geometric position observables.

## Uncapped optimum, then cap

If probability measures are allowed as weights (no amplitude bound), the optimal weight is
   
     [δ₀+δ_T+γ dt]/(2+γT),       minimum E_γ=2/(2+γT).

Indeed its exponential-kernel potential V(t)=∫exp(−γ|t−s|)dw(s) is the displayed constant everywhere; changing it by a signed zero-mass measure cancels the cross term, and the exponential kernel is strictly positive definite (its Fourier transform on the line is 2γ/(γ²+ω²)>0). The endpoint atoms make this an ideal optimum, not a directly allowable gradient pulse.

With amplitude cap W, the exact minimizer is saturated to W on [0,a] and [T−a,T], and constant b=W(1−exp(−γa)) on the central interval, where a is the unique solution in [0,T/2] of
     
     W[T−(T−2a) exp(−γa)] = 1.

At WT=1 the unique admissible density is uniform; for WT>1 both boundary layers have positive length. To verify, the potential of any density solves V″=γ²V−2γw with V′(0)=γ V(0), V′(T)=−γ V(T). Set it constant C=2b/γ in the center. On [0,a] the solution satisfying the left boundary and smooth joining is
   
     V(t)=2W/γ−(W/γ)[exp(−γt)+ exp(−γ(2a−t))].
   
It increases to C and lies below C wherever the density is saturated, with reflection at the right. Hence for any admissible perturbation the first-order pairing ∫V(w_new−w_opt) is nonnegative: subtract C, and on the saturated layers both terms have nonpositive sign, while in the center the potential difference is zero. Strict kernel positivity gives the global unique optimum. As W rises without bound each edge layer's mass tends to 1/(2+γT) and the central height tends to γ/(2+γT), recovering the uncapped result. The capped energy is
     
     C−(2 W²/γ)[(1−e^(−2γa))/γ−2a e^(−γa)].

For comparison the uniform rectangular waveform has E_γ=2(γT−1+e^(−γT))/(γT)². Both intervals and endpoint conditions concern the scalar gradient normalization; if finite slew is required this ideal capped solution is a benchmark lower bound, not physically realizable as written.

## From centroid variance to signal and mixture-error bookkeeping

With short-pulse block independent of the anchored position within each pore, the difference between using Y and the exact centroid c in a phase exp(i κ·Y) is bounded by |κ|² Var_e(Y)/2 in expectation, since the linear term about c cancels and e is the phase direction. If this anchor block is separated from the others by a gap G, replacement by an independent stationary start adds at most exp(−γG) by the Markov operator norm and unit-modulus phases; more gaps add their own such errors. Without that separation one can still use the weaker unconditional bound |κ| sqrt(Var_e(Y)) against the factor of arbitrary unit modulus. For **each** finite short pulse with normalized nonnegative weight v, after independent block replacement its single-factor characteristic error compared with an instantaneous stationary position also obeys
   
     error ≤ D |q|²/2 ∫∫ |t−s| v(t)v(s) dt ds

in a convex pore at constant diffusivity D. To see this compare exp(iq·∫v X) to its weighted average of exp(iq·X_t) by Taylor about the path average (linear cancels pathwise). The directional temporal variance is half the pairwise variance; the stationary spectral identity yields E|(e·X_t)−(e·X_s)|²≤2D |t−s| from the Dirichlet form of the linear coordinate. Multiplying ideal factors and telescoping adds these errors. These are deterministic systematic envelopes to add to observation noise and to the finite amplitude budget; no benefit is asserted if parameters are unrelated across pore types. Very short durations, large q, and relaxometry not captured by stationary reflecting diffusion can dominate other error terms.

Run python3 check.py | cmp - replay.txt for normalized waveforms and exact-envelope numerical evaluations.