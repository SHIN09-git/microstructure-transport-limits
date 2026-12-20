# Exact passive-spectrum cutoff for a first-order dual-phase-lag halfspace

Author-checked research note; not peer reviewed.

Consider the first-order differential dual-phase-lag law, not the exact time-delay law. The flux multiplier in Laplace frequency is k(1+βp)/(1+p), with p=τ_q s, β=τ_T/τ_q≥0, τ_q>0. Put a=(k/C)τ_q q for squared lateral wavenumber q. The decaying halfspace with prescribed inward heat flux and collocated temperature has a dimensionless impedance

    Z(p) = (1+p) / sqrt[(1+βp)(p²+(1+aβ)p+a)],

where the root is positive on p>0 and continued analytically. This is a positive Stieltjes response (constant plus nonnegative relaxation measure) if and only if either β≥1 or

    0 ≤ β < 1 and 0 ≤ a ≤ 1/(1+sqrt(1−β))².

There is a second range of real dispersion roots for 0<β<1 at large a, but the impedance there is not a positive Stieltjes response. Thus real roots alone do not settle this question.

### Proof

Solving the halfspace mode gives α²=q+Cs/[k(1+βp)/(1+p)]. The impedance is the reciprocal of multiplier times α, giving the claimed normalized expression. At β=1 the cancellation gives 1/sqrt(p+a); at β=0 see the [Cattaneo case](../cattaneo-collocated-stieltjes-threshold/README.md).

For β>0 put r_T=1/β. When the quadratic has real roots, write them −r₁,−r₂ with 0≤r₁≤r₂. Sort all three rates into nondecreasing x₁,x₂,x₃. The boundary value at p=−x+i0, away from roots, is

    (1−x) exp(−i nπ/2) / sqrt[β |(x−x₁)(x−x₂)(x−x₃)|],

with n the number of rates less than x, counted with multiplicity. This follows by multiplying the three principal inverse square roots. For distinct roots there is density −Im Z/π on the first band (x₁,x₂), with sign of 1−x, and on the final ray (x₃,∞), with sign of x−1; between them the imaginary part vanishes. For a double root that is the two smallest rates, the first band disappears and there is a simple real pole at its position; the residue is (1−x₁)/sqrt[β(x₃−x₁)] when x₁<x₃. Endpoint singularities at the simple branch locations are locally integrable. A keyhole contour or Cauchy integral then recovers Z as its density transform plus this pole, since Z=O(|p|^{−1/2}) and the contour indentation terms vanish for simple branch points; subtract the pole before indenting. In any range where the imaginary part is positive on an open piece of the upper lip, a positive Stieltjes representation is impossible.

Write Q(p)=p²+(1+aβ)p+a. For β>1, Q(−1/β)=(1−β)/β²<0 and, if a>0, Q(−1)=a(1−β)<0. Therefore r₁<r_T<1<r₂. At a=0 the same statement holds with r₂=1. Both bands have the required sign.

For 0<β<1 write t=sqrt(1−β). By its discriminant the quadratic has distinct real roots except between a_−=(1+t)^{-2} and a_+=(1−t)^{-2}; at the endpoints there is a double root. In the lower interval r₂≤1<r_T: at a=a_− the double rate is 1/(1+t)<1, and Q(−1)>0 for a>0 rules out a crossing (r₂=1 at a=0). Thus both bands have the required sign; the endpoint atom also has positive residue. In the open intermediate interval the conjugate nonreal roots are uncancelled branch points, ruling out a positive Stieltjes function. In the upper real interval r₁,r₂>r_T>1: the double rate is 1/(1−t)>1/β at a_+, and Q(−1/β)>0 rules out a crossing. Hence on (r_T,r₁) the imaginary part is strictly positive, including at a=a_+. This proves necessity there even though the dispersion roots are real.

### Interpretation

The constitutive model is classical: see [Thermodynamical consistency of the Dual Phase Lag heat conduction equation](https://arxiv.org/abs/1709.06825) and [Causality in non-fourier heat conduction](https://doi.org/10.1088/2399-6528/ac9774). The criterion here concerns positive relaxation of a *specified collocated surface transfer*, not causality or thermodynamic admissibility of the bulk law, and does not show prime novelty or claim a measured value. A finite beam integrating over q, multiple layers, noncollocation and model fit are separate problems.

Replay: python3 check.py | cmp - replay.txt. The standard-library rational tests inspect representative root-order/discriminant regimes including the double-root endpoints and the large-real-root counterexample; the proof is analytic.
