# Exact lateral cutoff for positive-exponential thermal memory

Author-checked research note; not peer reviewed.

A homogeneous scalar halfspace has heat capacity C>0 and a thermal conductivity multiplier
κ(s)=k∞+Σ_{i=1}^n cᵢ/(s+rᵢ), with n≥1, k∞≥0, cᵢ>0 and 0<r₁<⋯<rₙ. Here the thermal flux memory is a positive sum of exponentials, with an optional instantaneous part. At squared lateral wavenumber q≥0, its inward flux to surface temperature impedance is Z_q=(κ(Cs+qκ))^{−1/2}, normalized positive for s>0. Its nonnegative Stieltjes relaxation spectrum exists **exactly** for

    0 ≤ q ≤ q* = max_{0<x<r₁} C x / κ(−x).

The maximizing x* is unique. At the cutoff there is a positive spectral atom at rate x*. No assumption on the spacing of the relaxation rates is needed.

### Proof

Set Q(s)=∏(s+rᵢ), P=κQ, R=CsQ+qP, so that Z_q=Q/sqrt(P R). All polynomials have positive leading coefficients. κ(−x) increases strictly on every real interval avoiding a pole, with limits +∞ at each pole from the left and −∞ from the right. The negative zeros of P correspond to rates zᵢ in (rᵢ,rᵢ₊₁), and a last zero zₙ>rₙ if k∞>0 (otherwise κ(−x) tends to zero from below). These account for the degree of P; all simple. They cannot be roots of R for q>0, nor can any conductivity pole be a root of R.

On (0,r₁), κ(−x)>0, it is strictly convex, and the derivative of x/κ(−x) has the sign of κ(−x)−x dκ(−x)/dx. This numerator has derivative −x d²κ(−x)/dx²<0, starts positive and tends to −∞. The ratio vanishes at both ends, so there are two simple R rates in this interval if 0<q<q*, and a double one at q=q*. On each (zᵢ,rᵢ₊₁), i<n, x/κ(−x) runs continuously from +∞ to 0. Thus for 0<q≤q* there is at least one R rate in each such interval, and degree n+1 forces exactly one simple rate in each and no other rates. Write the lower two first-interval rates as y₀,y₁ and the subsequent ones y₂,…,yₙ. The sorted roots of P R occur in the order y₀,y₁,z₁,y₂,z₂,…,yₙ, appending zₙ if there is an instantaneous term.

Multiply the inverse principal square roots of the real linear factors. On the upper lip at s=−x, the inverse-root phase is exp(−i mπ/2), with m the number of crossed rates counted with multiplicity. Thus nonzero density −Im Z_q/π lies on (y₀,y₁), on (zᵢ,yᵢ₊₁), i<n, and additionally on (zₙ,∞) if present. In those intervals the sign of Q(−x) and the sign of sin(mπ/2) are both +1 for the first band, (−1)^i on the interior bands, and (−1)^n on the optional last ray. All densities are nonnegative. At a double first rate, the first band collapses and the simple pole residue is Q(−x*) divided by the positive square root of the remaining factors evaluated at −x*, including their leading constant, and is positive. Cauchy's formula on a contour around the negative cut recovers the Stieltjes representation: subtract that pole and the constant at infinity first; each simple endpoint has an integrable inverse-square-root singularity. For k∞=0 the constant at infinity is 1/sqrt(CΣcᵢ), otherwise zero. At q=0, sκ(s)=k∞s+Σ cᵢ s/(s+rᵢ) is complete Bernstein, so Z₀=(Csκ)^{−1/2} is Stieltjes by that class's argument characterization and reciprocal relation.

If q>q*, there are no R rates in (0,r₁). Any nonreal R root of odd multiplicity is an uncancelled branch point, and one of even multiplicity is a pole, both forbidden. If all R rates are real they are positive, since R(s)>0 on s≥0. When there is a P rate, the first combined rate must be z₁: there is no positive κ between r₁ and z₁ and hence no R rate there. Immediately after crossing this leading simple root, Q(−x)<0 and m=1, giving strictly negative density. In the only case without a P rate, n=1 and k∞=0, κ(−x)<0 beyond r₁, so R cannot have all rates real. This exhausts the cases.

### Exact two-rate example

Use C=1, k∞=0, c=(1,8), r=(1,2). The maximizer is x*=2/3 and q*=2/27. At q*, P=9s+10 and R=(s+2/3)²(s+5/3), so the remaining positive band starts at rate 10/9. At k∞=0 the high-frequency impedance constant is 1/3. The one-term case k∞=0 reduces to the [Cattaneo cutoff](../cattaneo-collocated-stieltjes-threshold/README.md).

A literature context for the kernel family is [Perez Ortiz and Vlasov on heat equations with memory](https://www.math.u-szeged.hu/ejqtde/p4648.pdf), where finite sums of exponentials approximate memory kernels. Their spectral setting is different; these are halfspace port results, not a validation of a particular kernel from real data. This finite-pole theorem does not by itself cover a continuous spectral measure without a limiting analysis.

Replay: python3 check.py | cmp - replay.txt (exact rational evaluation and coefficient identity).
