# Calibrated dynamic frequency extrapolation: the symmetric contrast arc governs stability

Author-checked research note; not peer reviewed. This transfers the [sharp contrast-noise exponent](../isotropic-viscoelastic-harmonic-measure-noise-exponent/README.md) and [finite probe design](../isotropic-viscoelastic-fekete-contrast-design/README.md) to known two-phase rheologies measured at complex sinusoidal frequencies. It does not apply to phase-only data or unknown constituent spectra.

Let c₁(s),c₂(s) be known nonzero positive quasistatic scalar relaxation moduli, and assume the effective two-dimensional composite is isotropic at all contrasts and has known phase fraction f. Calibrated full complex modulus at s=iω gives h(z)=effective modulus/c₂, z=c₁/c₂. Define

    α=(1−z)/(1+z),   x=α²,
    w=(1−sqrt(1−x))/(1+sqrt(1−x)),
    log h(z)=−2 α M(x).

For positive frequencies the phase arguments of the constituent moduli lie in [0,π/2] and their real parts are positive in the standard coercive model. Therefore Re z>0, |α|<1, compatible principal branches are fixed, and w lies in the disk. Assume a compact input frequency band (or finite union of compact bands) whose transformed complex arc Γ stays bounded away from α=0, and a target outside the observed and conjugate arcs with nonzero contrast. Assume K=Γ∪overline(Γ) is nonpolar and regular for the slit Dirichlet problem, e.g. a finite collection of regular compact arcs. Let w* be the transformed target in the disk. On the component containing it, let ω*=ω(w*,K,D\K).

**The deterministic minimax logarithmic error exponent is ω***, both for normalized readings M and for calibrated complex modulus on the stated compact nondegenerate model. A target in a component bounded only by observed arcs has exponent one. Below, exact exponents mean slack in exponent, not a uniform prefactor or an experimental guarantee.

### Main modifications from the real-contrast proof

The log-phase formula extends analytically from real positive contrasts. The transformation M(x(w))/(1+w)² is the same disk integral as in the previous proof and obeys conjugate symmetry. Therefore all admissible observation errors on Γ imply the same bound on its conjugate, and the two-constants upper estimate must use **K**, not Γ alone. The compact nonzero-contrast assumption allows conversion back and forth between modulus and normalized M at bounded cost: on the compact set the admissible h values are bounded above and away from zero and have branches controlled by the positive-real sector. The equality follows from the exponential phase representation and those bounds.

For the lower bound, take the Green equilibrium measure of K in the disk. Its conjugation symmetry follows from energy uniqueness. Approximate it by finite equally weighted configurations of conjugate pairs (real nodes can be repeated), and use the product of factors (w−a)/(1−bar(a) w) over these configurations, plus a factor w. It has real coefficients and vanishes at zero. Its modulus on K is exp[−N(V−o(1))] and at w* is exp[−N(U(w*)+o(1))], by the same continuous truncated Green-kernel proof as for a real interval. The Chebyshev-U sine transform embeds it exactly as a bounded real perturbation of θ with fixed mass f. This gives indistinguishable modulus pairs on the measured arc and separation with exponent U/V=ω*, and the fixed-volume homogenization closure realization follows as before. If the target is in a bounded slit component, the classical potential has boundary 1 throughout that component, giving exponent one.

For finite upper-design nodes one may use the complex radius-r Fekete products on K and the same rational interpolation. A conjugate-arc node corresponds to the conjugate of the response at an accessible positive frequency, and needs no separate measurement. This uses known frequency-to-contrast mapping; if that mapping is uncertain the argument no longer controls the analytic variable or endpoint of the extrapolation.

### Simple mapping check

For c₁(s)=1+s/(1+s), c₂(s)=1 and ω=1, z=(3+i)/2, α=(−3−2i)/13 and x=(5+12i)/169. An imaginary-frequency sweep is not a real contrast scan even in this elementary case. Relative phase errors or unknown sensor filtering cannot be accounted for by the scalar band model without calibration.

Replay: python3 check.py | cmp - replay.txt.
