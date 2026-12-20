# The physical relaxation measure is stable in the correct weighted metric without upper support

Author-side checked mathematical estimate, not independent review, experiment, or priority claim. This is the quantitative change-of-measure step for the [unbounded spectrum](../stack-pressure-unbounded-spectrum-frequency-threshold/README.md), and deliberately does not assert stability of harmonic measurement inversion itself.

Fix a>0 and M<∞. Let physical ν_i be probability measures on [a,∞) with first moments ≤M, and define ρ_i(dλ)=2ν_i(dλ)∫μ/(λ+μ)dν_i(μ) as in the spectral factorization. If ρ̂ denotes the pushforward by t=λ², then

    c W₁(ν₁,ν₂) ≤ W₁(ρ̂₁,ρ̂₂) ≤ C W₁(ν₁,ν₂),

where c,C depend only on a,M. In particular the relevant measurement-space W₁ uses squared *rates*, not the raw-rate metric on ρ. Further, moments of order p≥1 in ν are equivalent within fixed constants to moments of order (p+1)/2 in t under ρ̂. These estimates allow heavy tails but require the fixed lower rate and common first-moment bound.

## Forward

For a 1-Lipschitz t-test anchored to zero at a², Ψ(λ)=φ(λ²) has |Ψ|≤λ² and |Ψ'|≤2λ almost everywhere. The bilinear kernel Ψ(λ) μ/(λ+μ) has λ derivative bounded by 3μ (differentiate both factors) and μ derivative bounded by λ. Expand the difference of ν₁⊗ν₁ and ν₂⊗ν₂ one factor at a time, integrate the respective derivative bounds against the unchanged probability with mean ≤M, and take the Lipschitz dual. This yields the upper bound, including nonsmooth tests by approximation.

## Inverse

Let H(λ,μ)=λμ/(λ+μ), q_i(λ)=∫H(λ,μ)dν_i(μ), and m_i(dλ)=λρ_i(dλ)/2=q_i(λ)ν_i(dλ). Then a/2≤q_i≤M, |q_i'|≤M/λ using (μ/(λ+μ))²≤μ/λ, m_i has mass bounded above/below and first moment ≤M². Set φ_i=−log q_i, so ν_i=e^(φ_i)m_i and φ_i=T_iφ_i for

    T_i φ(λ)=−log ∫ H(λ,μ)e^(φ(μ)) dm_i(μ).

For the segment connecting the two bounded true φ_i, compare the T₁ output difference via directional derivative. The associated probability at λ is obtained from normalized e^φ m₁ by multiplying H and renormalizing. Its density relative to that base is uniformly bounded below: H≥a/2 and its normalizing expectation is bounded above by the first moment of e^φ m₁ after normalization, bounded in terms of a,M. Thus as λ varies, all directional probabilities share a mass β>0, giving

    osc(T₁ φ₁−T₁ φ₂) ≤ (1−β) osc(φ₁−φ₂).

The difference T₁φ₂−T₂φ₂ is O(W₁(ρ̂₁,ρ̂₂)) uniformly: before the log, test the m measures by H(λ,μ)e^(φ₂(μ)). This is uniformly O(μ) and has bounded μ derivative, since |H_μ|≤1 and |(e^(φ₂))'|≤C/μ. After converting m to raw ρ the extra μ/2 multiplier makes the derivative O(μ); that means a uniformly Lipschitz test in squared coordinate t. The log arguments have positive lower bounds. The oscillation contraction now bounds osc(φ₁−φ₂) by the measured W₁ distance. To fix its constant mode, subtract the difference at λ=a, use T₁(φ+c)=T₁φ−c, and the general sup-norm nonexpansiveness of T₁; this gives twice the magnitude at a bounded by the oscillation plus the forcing. Thus ||φ₁−φ₂||∞ is controlled. Finally test ν_i=e^(φ_i)m_i against a 1-Lipschitz λ function anchored at a. The difference of the exponential multipliers costs at most C||φ₁−φ₂||∞∫μ dm₁. With the multiplier held at e^(φ₂), the weighted anchored test after conversion to ρ again has derivative O(μ), yielding C W₁ in squared coordinate. This proves the inverse estimate without a compact upper interval.

For moments, a/2≤q≤M gives ∫ λ^(p+1)dρ=2∫ λ^p q dν between a and 2M times ∫λ^p dν. This observation also confirms the squared-rate measures in the argument have finite first moments. Conversely any ρ with finite second λ moment gives a physical ν by the previous surjectivity result and obeys the same moment relationship once its finite first moment follows from q≥a/2. Run python3 check.py and compare with replay.txt (exact finite norm and moment checks, not a numerical inverse proof).
