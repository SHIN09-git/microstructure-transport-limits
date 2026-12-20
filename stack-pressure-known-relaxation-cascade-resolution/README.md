# A known relaxation cascade imposes a sharp penalty on intrinsic pressure-phase resolution

Author self-check; no experiment, independent review or priority claim. A mathematical extension of the [raw memoryless damage result](../stack-pressure-memoryless-nonlinear-resolution/README.md). Loss is now local in a **filtered** pressure state rather than the instantaneous external waveform. This is consistent with a finite linear relaxation pre-model but not asserted for any actual battery or actuator.

Let K=(I+τ₁∂_t)^−1⋯(I+τ_r∂_t)^−1 on the periodic phase circle, with fixed known r≥0 and τ_j>0. The exact stable periodic inverse is exponential averaging over past times; it preserves the mean and contracts sup norm. For admissible mean-zero u, one observes raw D(u)=∫d(t,v(t))dt with v=Ku and deterministic absolute error ≤ε. Use the same bounded pointwise third derivative and centered intrinsic sensitivity a(t)=∂_v d(t,0)−mean as before, with a in a fixed periodic H^s ball, s>0. Then the minimax L² ambiguity for **a, not the externally visible K* a**, is

    Θ(ε^[s/max(s+k,3s/2+1/4)]),
    k=r+1/2 with amplitude-limited u,
    k=r+3/2 with slew-limited u.

Constants depend on the fixed time constants and can become inappropriate if relaxation times vanish with ε. The lower permits all raw evaluations even adaptive; an exponentially large finite design suffices for the upper by the same bandlimited net argument as in the preceding note. No optimal query-count bound is claimed.

## Upper

For two feasible profiles let g=a₁−a₂, A=||g||₂ and N proportional to A^−1/s with large fixed factor. Select v=ρ g_N/||g_N||₂, with g_N the low Fourier projection, and impose u=∏_j(I+τ_j∂_t) v so K u=v. This preserves zero mean. The elementary trigonometric coefficient estimate gives ||u||∞≤Cρ N^(r+1/2) and ||u'||∞≤Cρ N^(r+3/2), while ∫|v|³≤Cρ³√N irrespective of r. Comparing +u and −u yields |∫g v|≤2ε+C∫|v|³. Choose ρ a small constant times min(N^−k, A^(1/2)N^−1/4); this is admissible, the dot product is ≥ρ A/2 and the cubic remainder ≤ρ A/4. Thus A min(A^(k/s), A^(1/2+1/(4s)))≤C ε, yielding the rate. The finite net uses normalized Fourier vectors and these uniform bounds, not a prospective ability to read g.

## Lower through two complementary indistinguishability constructions

Use a localized real smooth bump a_h=h^(s−1/2) ψ((t−t₀)/h), periodically inserted with moments through order r+1 zero (use a derivative of a compact smooth bump). It has bounded H^s norm and L² separation of order h^s. A first, linear damage alternative is d_±=common positive convex baseline ±a_h(t)v. Under amplitude-limited input, v has uniformly bounded r-th weak derivative: ∂(I+τ∂)^−1=(I−(I+τ∂)^−1)/τ is a bounded sup-norm operator and derivatives commute across the factors. Under slew-limited input the same argument applied to u' bounds derivative r+1. For r=0 amplitude control use only the sup bound. Consequently subtract the Taylor polynomial through order r−1 (amplitude) or through order r (slew) at t₀; the zero moments and e.g. Sobolev W^(m,∞) Taylor remainder bound the whole perturbation by O(h^(s+k)). It is zero on any constant input.

Independently, take the saturating pointwise arctangent perturbations from the preceding note at size r_h proportional to h^((s−1/2)/2). The third derivative is uniformly bounded. The crude bound r_h ||a_h||₁ gives O(h^(3s/2+1/4)); no derivative regularity of v is needed for this part. A common large enough positive quadratic gives convexity and nonnegativity if desired, with exactly the same constant-pressure experiments. Use whichever construction has the larger exponent in h to make every observation compatible with both models under ε. Their L² separation proves the lower bound. No hidden assumption of higher derivatives of a particular pressure trajectory is required: smoothing is a property of the known cascade.

If the relaxation parameters are unknown, do not infer joint uniqueness from this theorem. In the linear submodel, any smooth observed external sensitivity b can be represented by a=(K*)^−1 b for each alternative cascade with changed intrinsic a, giving exactly the same pressure experiment whenever the profiles stay admissible; in a nontrivial prior this already supplies local aliases. Run python3 check.py and compare stdout with replay.txt for exact order arithmetic and an illustrative Fourier transfer identity.
