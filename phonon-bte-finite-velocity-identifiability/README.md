# Joint lifetime identifiability from a full relaxation-time Boltzmann temperature response

Research draft, author self-checked, no independent review or experimental data. This treats a finite projected-velocity prior with continuous lifetimes, not an arbitrary crystal or a full collision operator. It uses the **unapproximated** linear relaxation-time transfer in [Minnich, Phys. Rev. B 91, 085206](https://doi.org/10.1103/PhysRevB.91.085206), Eq. (4), in an infinite medium with energy conservation and a heat pulse proportional mode-by-mode to heat capacity. As a comparison, the weakly quasiballistic Eq. (14) only uses the projected mean-free-path coordinate and a weighted marginal; its mathematical observation law is analyzed separately in the [joint path note](../phonon-mfp-anisotropic-directions/README.md).

Let v be velocity projected onto the grating direction, and a=1/τ the positive collision rate, bounded above and below. Absorb weights C a into a probability ν on (v,a): the overall scalar cancels in the temperature transfer (use consistent absolute thermometric and driving normalization). Assume v takes finitely many possible values, not necessarily known, and their marginal weights are positive wherever listed. The conditional distributions of a need not be finite. Normalized Laplace-Fourier response at z>0 and signed q real is

     H(z,q)= [∫ 1/(z+iqv+a)dν] / [1−∫ a/(z+iqv+a)dν].

The complex response, rather than merely its modulus, is assumed given; for a parity-symmetric sample the response is real. The source proportionality and independent grating/time access matter. For z>0 the denominator is nonzero by |a/(z+iqv+a)|≤a/(z+a)<1.

**Theorem.** If at least two distinct projected velocities carry positive weight, exact H on any product of nonempty open intervals in z>0 and real q determines ν uniquely, including every conditional rate distribution. If all projected velocities are one common value v₀, H=1/(z+iqv₀) for every rate distribution. Thus this finite-velocity prior has a sharp geometric degeneracy. If physical total heat capacity is independently known, it fixes the remaining overall C-scale because normalization of ν uses ∫ C a and ∫ a^(-1)dν is then known. The theorem does not directly recover the dispersion relation, branch-resolved microscopic rates among modes sharing (v,a), or unprojected velocities from a single direction. No stability rate for inverting noisy temperature traces is claimed.

## Proof

Agreement on the open rectangle implies agreement throughout the connected real domain z>0, q real by real analyticity (differentiate under the integral and use a small local complex neighborhood with a denominator bounded away from zero). Fix a nonzero real Q and put T=Z+iQv, Z>0, λ=1/R. For R→∞,

     R H(RZ,RQ) =
         N(λ)/[1−λ B(λ)],
     N(λ)=∫(T+λa)^(-1)dν,
     B(λ)=∫a(T+λa)^(-1)dν.

Bounded rates guarantee an ordinary convergent power series in λ near 0 at fixed Z. Its constant term G₀(Z)=∫T^(-1)dν is the C a-weighted projected velocity transform. This determines the velocity marginal, by finite partial fractions, or by expanding for large Z and using the moment problem on an interval. Write π_j for its common masses at v_j.

For integer n≥1 suppose the two candidates have equal rate moments of orders <n separately at each v_j. Let Δ_j be the difference of their integrals of a^n on that fiber. Expand N=(R H)(1−λB) to order n. Terms using lower moments cancel; the n-th Taylor coefficient of N has sign (−1)^n, and the last B coefficient in λB contributes sign (−1)^(n−1) with the additional overall minus. Equality of response therefore gives

     ∑_j Δ_j (Z+iQv_j)^(-n-1)
       = G₀(Z) ∑_j Δ_j (Z+iQv_j)^(-n).

These are rational functions of Z, so their equality on Z>0 is an identity. At pole Z=−iQv_j, compare coefficients of order n+1. The left coefficient is Δ_j; only that fiber contributes to the right coefficient of that order, and it is π_j Δ_j. Since there is another positive velocity mass, π_j<1, forcing Δ_j=0. Induction gives every conditional moment and hence the conditional compact rate law on every fiber. For a sole common velocity, 1−∫a/(T+a)dν=T∫1/(T+a)dν, giving the exact loss of sensitivity (now T=z+iqv₀). The argument cannot simply replace finitely many velocity poles by a continuum spectrum.

Run python3 check.py | cmp - replay.txt. The exact illustration checks the first two nontrivial scaled-response coefficients for a same-velocity-marginal/same-mean-rate but differing-second-moment pair. It does not simulate thermal transients.