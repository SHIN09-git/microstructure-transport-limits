# Positive prediction of the layered wave discriminant from randomly located phase words

Research draft, author-side checked. A classical transfer expansion becomes an explicit **translation-blind phase-probe** formula for the full normal-incidence Floquet discriminant. It gives truncation error, a direct estimator and a sharp obstruction: complete three-point data can miss exactly the order-four effect, not merely opaque higher corrections. The estimator is not claimed practical at high accumulated contrast, and detecting stop-band boundaries needs a sign margin separate from estimating the discriminant.

## Exact ordered kernels

Let V: R/Z -> {0,1} be the phase, f its volume fraction, and c=1+eta V with real eta>−1. Consider u''+a² c u=0 at a=2 pi sqrt(x)>0, with reference coordinates (u,u'/a). Write R(t) for the 2x2 free rotation with rows (cos at,sin at), (−sin at,cos at). The perturbation generator is a eta V(t)K with K=−e_2 e_1^T. For the unit-period Floquet discriminant Delta (trace of the transfer), variation of constants gives the absolutely convergent expansion
\[
 \Delta(a,\eta)=2\cos a+
 \sum_{m\ge1}{(-a\eta)^m\over m!}\,
 {\mathbb E}\bigg[\prod_{j=1}^m V(U_j)\,
                    \prod_{j=1}^m\sin(a\ell_j)\bigg].
\]
Here U_j are i.i.d. uniform positions in the circle, and ell_j are their clockwise gaps after sorting, including the wrap gap. For m=1 its only gap is 1. To prove the formula order m, use the time-ordered Dyson integral over 0<t_1<...<t_m<1. Cyclically rotate the end rotation into the first one in the trace; each rank-one contraction contributes −e_1^T R(ell)e_2=−sin(a ell). The ordered simplex is the sorted i.i.d. law divided by m!. Absolute convergence also follows termwise from the bound below. The weight is invariant under common translation of all coordinates. Thus the expression is available even if each tuple has a fresh unknown uniform spatial origin; it observes only the known relative offsets and their phase labels, not a calibrated absolute phase.

For every L≥0 the absolute omitted tail is no greater than
\[
 T_L(\rho)=\sum_{m>L}{\rho^m\over m!},
 \quad \rho=a|\eta| f,
 \qquad
 T_L(\rho)\le e^\rho{\rho^{L+1}\over(L+1)!}.
\]
Indeed absolute sine products are at most one and E∏_j V(U_j)=f^m. One may further multiply each summand by min(1,(a/m)^m), from the AM–GM bound on the circular gaps and |sin(a ell)|≤a ell. In particular for two specimens with the same entire oriented phase laws through L and the same f, the discriminant difference is bounded by 2 T_L(rho), at any positive contrast and also negative eta>−1. If instead the C_m sup-error through L is δ_m, add Σ_{m≤L}(a|eta|)^m δ_m/m!. This follows by conditioning ordered kernel weights on the offsets relative to the first labeled position and averaging the translation, so the bound requires no independence of neighboring values of V.

The infinite-period propagating set is exactly |Delta|≤2. A certified finite margin outside or inside those thresholds can therefore be converted to a band/no-band decision. The series error alone does not certify where a gap edge lies if the trace is flat or extremely close to the threshold.

## Readout models and costs

One estimator of order m uses m uniform offsets around the common (possibly unknown) origin, sorts their circular gaps and multiplies the labels and the explicitly known sine factors. For independently refreshed symmetric label flips of known probability p<1/2, replace each Y by (Y−p)/(1−2p); the product remains unbiased conditional on all positions. Let g=1−2p. On fixed L, combining standard bounded-sample concentration with the explicit truncation tail gives a confidence interval for Delta. The order-m per-sample magnitude before multiplying the series weight is at most g^{-m}. This distinguishes exact fixed-size word sampling from an oracle returning tabulated all-offset correlations.

An optional unbiased untruncated estimator is particularly simple: draw M∼Poisson(tau) with tau=a|eta|/g (if eta=0 give the exact reference). For M≥1, sample one order-M term as above and multiply it by exp(tau)(−a eta/tau)^M; for M=0 contribute zero. Then add 2 cos a. It has expected M=tau labels and random correction bounded by exp(tau), hence finite variance. This is formally exact under the ideal phase/noise oracle, but the exponential bound may be prohibitive. If labels are exact, f>0 is known, and multiple probes can be made within one shared hidden-origin episode, one can instead draw order-M offsets conditioned on all being high by independent rejection within that frame. Their label factor is then absorbed into f^M, permitting tau=a|eta|f and expected raw point reads tau/f; this is not a prescription for noisy or spatially correlated hardware.

## Three-point ambiguity is sharp at fourth order here

For the [specific exact-three-point layered pair](../ct-three-deck-normal-incidence-stopband/README.md), let x_0=33² and write Delta_i(2 pi sqrt(x),eta). Their coefficients through order three are equal for every x by the formula. At x=x_0 the order-four difference is nevertheless strictly between .033 and .034. This uses the exact same fixed geometries, not an independent fit. The disagreement therefore has precisely fourth order in eta, and the rate O(eta^4) supplied by the three-word tail cannot in general be improved at fixed x.

For the analytic connection, the projected periodic calculation in the linked example gives common first-order center and common second-order diagonal shift (the latter uses only squared Fourier magnitudes). With x_c(eta) their common center through second order, the band endpoints are x_c ± x_0² |S_i| eta²+O(eta³). Apply the quadratic interpolation remainder for Delta_i−2 at its two periodic roots, evaluated inside the gap at x_c. At eta=0, (d/dx)² Delta=−2 pi²/x_0. Hence
\[
 \lim_{\eta\downarrow0}{\Delta_A(2\pi\sqrt{x_c(\eta)},\eta)-\Delta_B(2\pi\sqrt{x_c(\eta)},\eta)\over\eta^4}
 =\pi^2 x_0^3 (|S_A|^2-|S_B|^2).
\]
Because the lower-order differences vanish identically in x and the transfer is analytic, this limit is also the fourth Taylor coefficient difference at the **fixed** x_0. The independently developed finite-interval checker in this folder expands the exact layer transfers in eta at x_0 and encloses that coefficient directly; its interval lies within the independent S-based enclosure. The [finite contrast-two result](../ct-three-deck-contrast-two-stopband/README.md) supplies a separate full stop-band certificate, not an extrapolation of this leading Taylor term.

This is a sufficient model-specific measurement prescription, using classical transfer and rank-one Dyson algebra. It does not identify a practical sampling budget for high Bragg orders, gap robustness to manufacturing, an experimental property of any optical material, nor a global wave exclusion in multiple dimensions.

    sha256sum -c SHA256SUMS
    python3 check.py | cmp - replay.txt
