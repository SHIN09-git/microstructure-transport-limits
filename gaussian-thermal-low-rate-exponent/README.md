# A square-root low-rate boundary for Gaussian thermal memory

Author-checked research note; not peer reviewed. In the [collocated Gaussian halfspace model](../gaussian-thermal-atomic-diffuse-memory/README.md), write normalized Z=E(w)/κ, E(w)=exp(w²)erfc(w), w=√(bC)√s/√κ, with b,C>0. Suppose the constitutive spectral measure has density c r^α exactly for 0<r<r₁, with c>0 and 0<α<1, and an arbitrary admissible Stieltjes tail starting at r₁>0. Let k₀=κ(0)>0. Then:

* If α<1/2, every finite Gaussian spot fails Stieltjes positivity.
* If α>1/2, the upper-cut sign is correct sufficiently near zero, but this alone does not prove global positivity.
* If α=1/2, the low-rate sign is wrong for b<π³c²/(4Ck₀) and correct near zero for b above it. No equality claim is made.

There are also globally positive Gaussian examples with a continuum of memory rates down to zero (constructed below). In those examples every nonzero individual lateral mode fails the positive-spectrum test.

### Low-rate analysis

At s=−x+i0 for x↓0 the conductivity has real part k₀+O(x^α) and imaginary part −π c x^α. For the real part, subtract the zero-frequency integral on (0,r₁) and rescale r=x t to obtain c x^α times PV ∫₀^{r₁/x} t^{α−1}/(t−1) dt. The rescaled principal value stays bounded since 0<α<1; the weighted tail makes only O(x) change. Therefore

    Im(1/κ) = (π c/k₀²) x^α + o(x^α),
    w = i √(bC/k₀) √x + O(x^{α+1/2}).

Expand E(w)=1−2w/√π+O(w²) and use the actual upper-lip continuation. It follows that

    Im Z(−x+i0) = (π c/k₀²) x^α
                  − (2√(bC)/(√π k₀^{3/2})) √x
                  + o(x^α+√x).

The stated comparisons follow directly. A wrong boundary sign at smooth points continues to some upper-half-plane points, ruling out a Stieltjes representation.

### Constructive global example down to zero

For b=C=k∞=1, take density ε r(1−r) on [0,1], 0<ε≤1/10000. Its finite cutoff edge is zero; hence the [pure-mode cutoff theorem](../continuous-thermal-memory-cutoff/README.md) rejects every q>0. For the Gaussian response, write κ=1+ε J. The polynomial difference-quotient trace bound gives |J(−x+i0)|≤3 on [0,1], as before: the derivative is ≤1, the real logarithmic term has magnitude ≤2/e, and the imaginary term has magnitude ≤π/4. Outside [0,1] on rates x≥0, |J|≤1/2 by endpoint comparison. Thus κ is positive there and the upper-lip impedance imaginary part is negative.

On the memory band, put u=Re κ, so u∈[3/4,5/4], and first plug the real u into the analytic map f(k)=k^{-1}E(i√x k^{-1/2}). Then −Im f(u)=u^{-1} e^{-x/u} erfi(√(x/u)) > (2/45)√x, using u^{-1}≥4/5, e^{-4/3}>1/9, and u^{-1/2}>1/2. On the vertical segment from u to κ we have |k|≥3/4 and |k−1|≤1/4. The w-arguments have Re≥−1 (e.g., compare to i√x by the derivative bound on the disk). Using |E|<6 and |E′|<24 from the Gaussian integral, differentiation gives

    |f′(k)| ≤ 6(4/3)² + 12(4/3)^{5/2} < 40.

As |Im κ|≤πε x, the error relative to f(u) is bounded by 160ε√x < (2/45)√x. So the upper-lip sign is strictly negative also throughout (0,1]. The cutoff endpoint x=0 has bounded transfer and the outer-circle transfer decays as O(|s|^{-1/2}), as in the previous Gaussian note. Cauchy's integral recovers the positive density, proving global Stieltjes positivity.

This example uses a linear low-rate density, not the exact power hypothesis of the first part; its direct proof avoids an asymptotic tail assumption. The results concern analytic positivity, not a physical measurement of weak slow processes.

Replay: python3 check.py | cmp - replay.txt. The exact rational checker certifies the constant margins used in the example.
