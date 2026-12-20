# Sharp raw-damage resolution for a pointwise nonlinear pressure-response model

Author-side checked mathematical result; no independent review, experiment, or operating recommendation. This strengthens the ideal [phase derivative oracle](../stack-pressure-phase-resolution/README.md) by measuring raw integrated damage instead. The optimal exponent improves relative to an arbitrary smooth nonlocal waveform functional, but only under a pointwise **memoryless** response prior. Experimental long-term battery aging can have substantial memory; the theorem is not assumed true for the motivating [stack-pressure study](https://doi.org/10.1038/s41560-026-02087-6).

## Model and rates

Let phase t run over one periodic cycle. A waveform u has mean zero and satisfies either |u|≤1 (amplitude class) or |u'|≤1 (slew class; mean zero then bounds the amplitude by 1). One measures

    D(u)=∫ d(t,u(t)) dt

with deterministic absolute error ≤ε, including constant or affine baselines if the same d is used throughout. At almost every phase, d is C³ on the allowed pressure interval with a common bound on |∂_P³d|. Let a(t)=∂_P d(t,0)−mean_t ∂_P d(t,0) lie in a fixed periodic H^s ball, s>0. No phasewise output is measured. The minimax L² ambiguity for a, given the entire allowed raw waveform oracle, has exponent

    Θ(ε^[s/max(s+k, 3s/2+1/4)]),
    k=1/2 for amplitude-only controls; k=3/2 for slew-limited controls.

A sufficiently large finite, nonadaptive design attains the same order (a coarse net proof below, not a useful sample-count guarantee). Saturation thresholds are s=1/2 and s=5/2 respectively. This is a restricted mathematical comparison, not permission to infer phase maps from uncalibrated pressure experiments.

## Upper by waveform alignment, not noisy numerical differentiation of individual modes

Suppose two admissible d have outputs consistent with the same ε-noisy data. Compare both +u and −u. Taylor's formula with the pointwise third-derivative bound implies for g=a₁−a₂

    |∫g u| ≤ 2ε + C ∫ |u|³.

Let A=||g||₂, choose Fourier bandwidth N of order A^−1/s with sufficiently large constant so ||g_N||₂≥A/2, and put u=τ g_N/||g_N||₂. Elementary trigonometric Bernstein bounds via coefficient Cauchy–Schwarz give ||u||∞≤Cτ√N and ||u'||∞≤Cτ N^(3/2); also ∫|u|³≤Cτ³√N. Take τ as a sufficiently small multiple of min(N^−k, A^(1/2) N^−1/4). The control is admissible and the cubic remainder ≤τ A/4, while ∫gu≥τ A/2. Consequently min(A^(1+k/s),A^(3/2+1/(4s)))≤C ε, giving the stated bound. Existence of one feasible model and this diameter bound suffice for an estimator; no computational efficiency claimed. To obtain a finite version for target A₀, take N proportional to A₀^−1/s, use τ based on A₀, and replace the unit-vector selection by a fixed 1/4-Euclidean net on the real mean-zero Fourier sphere through N. For A≥A₀ a nearby net vector preserves the lower dot-product bound, and the same amplitude, slew and cubic bounds apply. Measuring both signs of each net vector gives the bound with exponentially many possible queries; no tight query complexity is claimed.

## Matching lower: a localized phase feature and bounded pressure nonlinearity

With smooth compactly supported mean-zero bump ψ, set a_h=h^(s−1/2) ψ((t−t₀)/h), scaled by a small fixed factor. Its L² norm is proportional to h^s and its H^s norm stays bounded (integer derivative scaling and interpolation). Put r=κ h^((s−1/2)/2) with fixed κ chosen to respect the third-derivative bound, and define a pointwise perturbation

    d_±(t,P) = B(P) ± a_h(t) r arctan(P/r).

The linear phase sensitivity is ±a_h, and the third derivative difference is uniformly bounded since ||a_h||∞/r² is bounded. The common B can be chosen constant plus a quadratic so that both d≥0 and convex in P across the prescribed interval; it does not alter the centered sensitivity, and its third derivative is zero. For s≥1/2 a fixed bounded curvature suffices for all small h. For s<1/2 this particular lower construction does not impose an additional uniform curvature bound (not part of the class). Constant pressure gives identical D_± because a_h has integral zero.

For amplitude-only waveforms, bounded arctangent and bounded input give |D_+−D_-|≤ C h^(s+1/2) min(r,1). For slew-limited waveforms subtract arctan(u(t₀)/r) in the integrand by the zero bump mean, then use the phase Lipschitz bound, obtaining C h^(s+1/2) min(r,h). The exponents of h in these bounds are max(s+1/2,3s/2+1/4) and max(s+3/2,3s/2+1/4), respectively. Take h a sufficiently small multiple of ε raised to the reciprocal of the relevant exponent. The two full pressure input/output oracles are then indistinguishable under the deterministic error, yet their sensitivity distance is proportional to h^s. This proves the matching lower, even for adaptively chosen raw waveforms.

Run python3 check.py and compare stdout with replay.txt. The script verifies exponent arithmetic; the rate proof does not rest on a fit or simulation.
