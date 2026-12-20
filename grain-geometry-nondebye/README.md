# A passive non-Debye grain response from identical local relaxation times

Author-side analytic note. [Fleig (2000)](https://doi.org/10.1016/S0167-2738(00)00627-5) and [Fleig (2002)](https://doi.org/10.1016/S0167-2738(02)00274-6) already reported geometry-dependent distortion of grain-boundary impedance. We derive an exact positive relaxation measure, and a high-frequency logarithmic tail from the [junction-line DC expansion](../grain-junction-weak-contact-curvature/README.md). This ideal zero-thickness circuit/continuum model cannot exclude electrode, dielectric, finite-film, or chemical mechanisms in a measured spectrum. We do not claim the general phenomenon or an experimental validation.

## Local constitutive model

Keep the DC model, with identical real bulk conductivity σ and no bulk capacitance. Give face f a normal **surface impedance** (ρ_f r_0/(1+pτ)), with Re p≥0, fixed r₀>0 and τ>0. All local relaxation times are exactly τ (the interface capacitance per area is proportional to 1/ρ_f in this parametrization). There is no added tangential surface current. For the fixed projected mean flux q define Z_q(p)=q^T R_eff(p) q, using the same normalization by cell volume V.

On the Hilbert space of periodic divergence-free mean-zero bulk fields, with bulk L² norm, let C send v to the face traces sqrt(ρ_f) v·n_f in the direct sum of face L² spaces. Its domain is the fields whose face traces are in L²; it is dense (contains smooth solenoidal fields) and closed by distributional normal trace continuity. Define (eta_f=sqrt(ρ_f) q·n_f). For positive real r, minimizing (sigma^{-1}‖v‖²+r‖β+Cv‖²) gives the identity
     
     R_r[q] = σ⁻¹|q|² + (r/V) ⟨β,(I+σr D)^−1 β⟩,
     D = C C* .
     
For example, the minimizer is (−σr C^*(I+σrD)^−1β), well-defined by the closed-operator resolvent, and substitution or the normal equation yields the expression. Let μ_q be the nonnegative spectral measure of D with probe β. Its mass is V B₀[q]; its atom at zero is V B_∞[q], by the [two DC slopes](../grain-interface-dc-scaling/README.md). This result uses a single measured macroscopic load, not access to every spectral mode.

## Exact passive spectrum despite a single local time

Substitute r=r₀/(1+pτ) and analytically continue the DC formula to obtain
     
     Z_q(p)=σ⁻¹|q|²+(r₀/V) ∫ [1+σr₀λ+pτ]^−1 dμ_q(λ).
     
For Re p>0 both sides are analytic. The cell problem can also be posed directly using positive-real face admittance ((1+pτ)/(ρ_f r₀)) with a real positive bulk conductivity; on the piecewise H¹ affine-periodic potential space, coercivity modulo a common constant and standard analytic dependence give the matching continuation. A normal flux response defined through the inverse effective tensor is well-defined there because the positive-real potential form gives a strictly accretive effective tensor. The boundary value at p=iω follows either by continuity of that coercivity or directly from the integral. Normalized by V, this is a positive measure of Debye responses with times
     
     τ_eff(λ) = τ/(1+σr₀λ) .
     
Thus the observed spectrum can contain many shorter times, and at most τ as a local-time endpoint, even though the interfaces each have exactly one common time. An affine DC response corresponds to μ supported at zero and gives one macroscopic Debye term in that direction. Nonzero edge charges force μ to have unbounded positive support (the first λ moment diverges), so no finite sum of Debye arcs represents the ideal projected response in that case. It does not follow that any given fit of a small number of arcs is poor at experimental precision.

## Sharp high-frequency real tail

Let (C_q=(2π)^{-1}∑_γ |γ| c_γ²), without the volume normalization. Define
     
     H(z)=∫ λ/(1+zλ) dμ_q(λ).
     
The real DC theorem gives (H(s)=C_q log(1/s)+O(1)) for s↓0. This error extends uniformly to any complex sector (|arg z|≤π−δ) in the form (H(z)=C_q log(1/z)+O_δ(1)), principal log. To see it, the positive difference H(s)−H(2s) is bounded for small real s and controls a fixed multiple of (int_{1/s≤λ≤2/s} λ,dμ_q). Thus successive weighted dyadic masses at large λ are uniformly bounded. The resolvent difference at z and s=|z| is bounded by a sector constant times (int λ[sλ/(1+sλ)^2],dμ_q), which is O(1) by summing a geometric weight over dyadic shells and bounding the remaining finite low-frequency mass directly. The difference between the two logarithms is bounded in the sector. This argument does not assume spectral density or an analytic continuation of the real proof's geometric trial functions.

Since (R_r[q]=σ⁻¹|q|²+rB₀[q]−(σ r²/V)H(σr)), take p=iω with ω→+∞. The exact asymptotic statements are
     
     Re Z_q(iω) = σ⁻¹|q|²
           + [σ r₀² C_q/(V τ²)] (log ω)/ω² + O(ω⁻²),
     Im Z_q(iω) = −r₀ B₀[q]/(τω)+O(ω⁻²).
     
A fixed choice of units for ω, or using log(ωτ) instead, changes only the remainder. The logarithm in the real tail is absent from any finite Debye sum. For the half-shifted unit-cube stack and q=e_x, (C_q/V=1/π); its aligned counterpart has the same B₀ but no log term in this model. Finite thickness or an altered junction law can regularize the mathematical high-frequency tail; specifically the [prescribed graded DC collar](../grain-junction-grading-cutoff/README.md) has finite quadratic coefficient at fixed grade and a different asymptotic ordering.

## Replay

Run `python3 check.py | cmp - replay.txt`. The replay checks the rational relaxation sum identity separately from the log-prefactor algebra in the matched cubic example. The unbounded-spectrum conclusion is a mathematical prediction, not an instrument claim, equivalent-circuit fit, or finite-frequency design specification.
