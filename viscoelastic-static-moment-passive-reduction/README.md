# Passive reduced viscoelastic memory from static solves, with uniform-time error

Author-checked research note; not peer reviewed. This is a scalar-loading reduction for the [common local rate model](../common-viscoelastic-rate-spectral-mass/README.md) in quasistatic homogenization. It uses positive Gauss quadrature on the actual slower spectral measure, not a fitted set of test frequencies. Related reduction and internal-variable interpretations are studied in [Model reduction by mean-field homogenization in viscoelastic composites](https://pmc.ncbi.nlm.nih.gov/articles/PMC7655739/) and the spectral background in [Cherkaev](https://doi.org/10.1098/rsta.2019.0106); the note isolates static moment access, retained intrinsic mass and an explicit all-time error.

Use the common-rate representation with relaxed value f₀, exact intrinsic mass m_I, compressed operator T, spectral measure μ_g of T on g, and a ≤ λ ≤ b. The slower measure in λ-coordinate is

    dν(λ)=dμ_g(λ)/[λ(1+λ)],     rate(λ)=r/(1+λ).

Here ν([a,b])=H(C+M)[E]−H(C)[E]−H(M)[E]. The time-domain relaxation modulus is f₀+m_I exp(−r t)+∫exp(−rt/(1+λ))dν.

### Access the slower moments without a frequency sweep

Three static solutions give f₀, H(C+M)[E], H(M)[E] (or a degenerate-infimum limit for M); the relaxed corrector also gives m=∫u₀:M:u₀. The moment ∫(1+λ)^{-1}dμ_g = f₀+m−H(C+M)[E]. For k≥1,

    ∫ λ^k dν = ∫ [λ^{k−1}/(1+λ)] dμ_g.

Ordinary polynomial division expresses this using ∫(1+λ)^{-1}dμ_g and finitely many ordinary moments ∫λ^j dμ_g=<g,T^j g>, computable by repeated compatible projection in the *same static relaxed tensor* C. The constant ν moment is the displayed three-static gap. In particular a k-node Gauss rule for ν can be constructed in exact arithmetic from its first 2k moments using these static operations. If ν already has fewer support points, its smaller exact rule suffices. Estimating ill-conditioned moments from real noisy constitutive inputs is outside the claim.

### Uniform error and passivity

Use the Gauss rule with nonnegative weights and nodes in [a,b], and retain f₀ and the intrinsic atom unchanged. The model is passive and has the exact effective instantaneous and relaxed moduli, and exactly the correct intrinsic mass. Its quadrature error for any given time is at most twice the mass of ν times the best degree-(2k−1) uniform polynomial approximation error of exp(−rt/(1+λ)) on [a,b], since all such polynomials integrate exactly in both. For any Bernstein ellipse with leftmost real part >−1 the analytic function is bounded by 1 on its boundary **uniformly in t≥0**. Thus for any fixed

    1<ρ<ρ*=(sqrt(1+b)+sqrt(1+a))/(sqrt(1+b)−sqrt(1+a))

the all-time error is at most C_ρ ν([a,b]) ρ^{-2k}, using Chebyshev coefficient bounds. The same bound, with another fixed C_ρ, is uniform over Re s≥0 for Laplace–Carson stiffness: s/(s+r/(1+λ)) is bounded uniformly in s on a fixed allowed ellipse, since the complex effective rate has real part bounded away from zero there. If a=b the slower rate is already single and no ellipse is needed.

The constants worsen as the allowed rate ratio grows. If the slower **rate** measure can be accessed in dyadic bins, one can instead apply a k-node Gauss rule in each bin: each subwindow has rate ratio at most two and a fixed permitted ellipse, so O(log(κ) log(1/η)) atoms suffice for uniform error η times slower mass, with κ=(1+b)/(1+a), adding a constant for κ near one. The binned claim assumes those local moments are available; the static moment identity above does not directly provide them. This does not assert optimal asymptotic atoms or any material fit.

Replay: python3 check.py | cmp - replay.txt (exact rational slow-moment identities).
