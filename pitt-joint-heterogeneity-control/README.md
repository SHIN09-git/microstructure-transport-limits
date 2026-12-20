# Calibrated kinetic multipliers identify joint diffusion-time and exchange-rate heterogeneity

Author self-check for an ideal spherical ensemble; not a demonstrated way to rescale physical battery interfaces. The significance of asking for joint, rather than separate, heterogeneity is motivated by single-particle work: [Min et al., Energy & Environmental Science (2023)](https://doi.org/10.1039/D3EE00953J) directly compare diffusion and reaction times, while [a thin-electrode/single-particle comparison](https://doi.org/10.1149/1945-7111/ae6e9a) emphasizes that an apparent diffusion coefficient can vary with assumed diameter and puts emphasis on time constants. Neither source is assumed to implement the multiplier below. The original [finite-Robin forward model](https://doi.org/10.1016/j.electacta.2012.04.050) and [common-kinetics ensemble result](../pitt-robin-common-kinetics-identifiability/README.md) do not require or supply this heterogeneous identification argument.

## Measurement assumption and result

For each sphere let λ=√D/R and a=k/√D. The joint active-volume probability μ of (λ,a) is arbitrary on a known compact positive rectangle; they may be correlated. In each protocol an externally known scalar c>0 multiplies **every particle's own** rate k by c, without changing D, R, reservoir step, particle availability or active-volume weights. Under that calibrated idealization, the exact aggregate normalized PITT deficits observed at all c in any nondegenerate positive interval identify μ. No geometric scale follows from these data. The conclusion is purely conditional on genuinely uniform multiplicative control; changing SOC, temperature or electrolyte need not implement it.

## Transform and moment separation

For each c form W_c(z)=z²[1−z²∫₀∞Q_c(t)e^(−z²t)dt]. The radial spherical solution as in the linked forward note gives
     
    W_c(z) = 3c E[λa] − 3c² E[λa²/(z+ca−λ+z(coth(z/λ)−1))].

On the compact positive prior and compact c interval the coth correction is uniformly exponentially small for large positive z. Write the coefficient of z^(−n−1), n≥0, as 3(−1)^(n+1)c² P_n(c). Then
     
    P_n(c) = ∑_(j=0)^n binom(n,j) (−1)^(n−j) c^j E[λ^(n−j+1) a^(j+2)].

Exact asymptotic coefficients and polynomial interpolation separate these mixed moments. Taking n=i+j gives all ordinary λ^i a^j moments of the finite measure λa² μ. Polynomials are dense in continuous functions on the compact rectangle; the weighted measure, and then μ by division by λa², are unique. In particular matching the separate marginal laws alone is not enough to match the full controlled responses. The active-volume weighting belongs to the measurement model, not to a number distribution.

## Finite individual orders are robust to an explicit, but deteriorating, power

For a fixed n, n+1 distinct calibration multipliers suffice to determine all coefficients of P_n. At each multiplier sample n+2 distinct positive-real roots ν_i Z. A fixed Vandermonde solve in 1/ν_i separates the coefficient through degree n+1, including the constant. The next-term truncation is O_n(Z^(−n−2)), so the resulting order-(n+1) coefficient has error O_n(Z^(−1)) after scaling. If the source is a uniformly ε-accurate full deficit curve, each W error is ≤ε ν_i² Z²; after scaling and the two fixed interpolation solves, the moment error is at most C_n[Z^(−1)+ε Z^(n+3)]. Taking Z=ε^(−1/(n+4)) gives C_n ε^(1/(n+4)). Constants depend on priors, node separations and moment order and may be large. Each root-frequency transform is computed from a curve, not a lone time reading. This bound is not an optimal rate for the joint law or a uniform guarantee over orders.

## Check and interpret

The exact replay uses two synthetic laws with the same λ and a marginals and the same first two transform coefficients for every c, but with different λ-a association. One law assigns a=1 to the λ=1 or 3 group and a=2 to the λ=2 group; the second reverses those assignments. Their next coefficient differs by exactly 9c²/2 (first minus second). Thus the lowest moments can miss a real correlation even with the ideal intervention; the full coefficient family is what separates it.

Run `python3 check.py | cmp - replay.txt`. No experimental trace is fitted. No result is asserted for a single rescaling, unknown c, a fixed finite set at all orders, porous electrolyte transport, loss of active area under the intervention, or recovery of dimensional D,R,k without extra measurements.
