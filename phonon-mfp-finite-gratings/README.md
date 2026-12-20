# Resolution law with finitely many transient gratings

Research draft, author self-checked; no independent review or experimental data. We use the fixed scalar suppression kernel of [Maznev, Johnson and Nelson](https://doi.org/10.1103/PhysRevB.84.195206). Assume probability densities on Λ∈[0,1] in a fixed bounded class if α=0 or C^{0,α} class if 0<α≤1. For the lower bound the class contains a uniform-norm/Hölder neighborhood of the constant probability density 1, within normalized densities. All measurement locations lie in a fixed nonempty positive wavenumber-squared band. Querying Fμ returns any value within ε of truth. We address deterministic adaptive or fixed designs, not random designs, independent stochastic noise, finite precision or variable kernel parameters.

## Result

For budget N≥1, the worst reconstruction error in W₁ and in uniform accumulation/CDF distance has order

     [1+min(N,log(1/ε))]^(-1-α),

with log(1/ε)=∞ in the exact case (take ε≤1/2). A fixed grid of order min(N,log(1/ε)) of chosen gratings attains this. Even deterministic fully adaptive locations cannot improve the exponent or budget dependence. The finite-query lower is for uniform accumulation, not every pre-specified single threshold.

## Upper

Use a fixed positive subinterval [p₀−s,p₀+s] of the band, with s<p₀. Taylor expansion of 1/(1+pΛ²t²) about p₀ has geometric ratio ≤s/p₀<1; thus Fμ is uniformly exponentially approximable in degree m−1 on this subinterval. Take m Chebyshev roots in that interval, m≤N, and interpolate. On [-1,1] the Lagrange cardinal polynomial at root x_j has size at most m since |T'_m|≤m² and |T'_m(x_j)|≥m; therefore the Lebesgue constant is at most m². The recovered band curve differs from truth by at most C m²(ε+q^m) for fixed q<1. For ε>0 take m=min(N,max(1,floor(log(1/ε)))); for ε=0 take m=N. This yields exp(−c m) accuracy, up to a fixed factor for small m, on the smaller fixed band. Apply the density-prior band theorem from the [companion accumulation note](../phonon-mfp-accumulation-rates/README.md): even cosine moments propagate by analytic continuation and the compact periodic primitive is approximated by a Jackson kernel at order m^(−1−α). The uniform CDF bound implies the W₁ bound. An exact consistent candidate or any suitable worst-case approximation gives this bound; the proof is not a practical numerical solver guarantee.

## Finite-query lower

Feed the algorithm the exact transcript from g₀=1. Its deterministic adaptivity then specifies a fixed list of at most N locations. Divide [0,1] into M=2(N+1) intervals of length h=1/M. Choose a fixed nonnegative smooth nonzero bump ψ supported strictly inside (0,1). Put a copy in each interval, ψ_i(Λ)=h^α ψ((Λ−ih)/h), and look at g±=1±c∑ v_i ψ_i with |v_i|≤1. For small fixed c these remain positive and have uniformly bounded C^{0,α} norm (L∞ for α=0), including across cell boundaries, since the bump vanishes off the interior and the copies have support separated by a fixed fraction of h. Impose the N linear equations of equal readings at the fixed locations, together with the mass equation ∑v_i∫ψ_i=0. At a vertex of this section of the cube, at least M−(N+1) coordinates have |v_i|=1: otherwise a nonzero null vector supported on unsaturated coordinates allows motion both ways while remaining feasible. Both candidates give the same transcript, including its location choices, by induction on the queries.

Test W₁ with the continuous piecewise function φ|_(cell i)=sign(v_i) h χ((Λ−ih)/h), where χ is a fixed nonnegative 1-Lipschitz tent zero at 0 and 1. It is globally 1-Lipschitz. The test difference is 2c h^(2+α) (∑|v_i|) ∫ψχ ≥ c′ (N+1)^(−1−α). One target has at least half this error under a common reconstruction. This proves the budget lower even without noise. With noise the companion band theorem separately gives log(1/ε)^(−1−α) ambiguity, using compactly supported Hölder perturbations with identical low moments and noisily indistinguishable curves even if all positive wavenumbers are available. An adversarial oracle can answer the same midpoint curve at every adaptively chosen position. Combining the lower bounds gives the result.

Run python3 check.py | cmp - replay.txt for a rational finite cube-section illustration. The checker is not an exhaustive search over experimental designs.