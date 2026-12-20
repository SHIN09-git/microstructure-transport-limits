# Raising every activation barrier without changing one exact desorption ramp

Author self-check; no steel data, experimental refit or peer review. This sharpens the [single-ramp counterexample](../tds-single-ramp-atomic-versus-continuum/README.md) for the independent first-order distributed model, motivated by the energy/prefactor tradeoff in [The fingerprint method for analysis of thermal desorption spectra](https://doi.org/10.1038/s41529-025-00718-z). The obstruction permits an unrestricted **upper** prefactor range, not a prescribed bounded attempt-frequency law. Energies below are divided by the gas constant.

## A sharp directional equivalence

Let s₀>0 be the known reciprocal rate, T₀>0 the starting temperature, and F_E(T)=∫_{T₀}^T exp(−E/θ)dθ. Fix 0≤E₁<E₂. A true population with one barrier E₁ and a single positive A₁ can be represented **exactly throughout the same ramp** by a positive probability population whose entire energy distribution is concentrated at the different barrier E₂, with prefactors in [A₁,∞) unbounded above. Conversely, one true atom cannot be represented using a lower common barrier with arbitrary positive prefactors. More broadly, any joint input population with barriers between 0 and E₂ can be matched at the chosen rate by an output population supported entirely at E₂. When the first population assigns positive mass below E₂, that same matched population fails at every different rate, with a strict survival discrepancy of predictable sign for every T>T₀. This last result concerns the specified single-barrier replacement, not arbitrary two-barrier competing populations or uniqueness from two ramps.

## Proof: time-change as a Bernstein function

Use x=F_E₂(T) as the dose coordinate and h(x)=F_E₁(F_E₂⁻¹(x)) for x≥0. For y=1/T, h'(x)=exp[(E₂−E₁)y] and
    −d/dx = y² exp(E₂y) d/dy.
Applied to a function of y with nonnegative power-series coefficients, this operator preserves that class. By induction h' is completely monotone (indeed the successive signs are strict since E₂−E₁>0). Therefore h is a Bernstein function with h(0)=0 and is strictly concave. By the [Bernstein function characterization](https://doi.org/10.1515/9783110269338), Theorems 1.4 and 3.7, exp(−s₀A₁ h(x)) is the Laplace transform of a unique probability law of Y=s₀ A₂ on the nonnegative real axis. Using this distribution of A₂ at barrier E₂ gives identical normalized survivor and hence identical ideal release curves. The kernel depends continuously on bounded input parameters against any fixed positive x; standard uniqueness and weak continuity of Laplace transforms therefore make the replacement a measurable probability kernel, so averaging the componentwise replacements also applies to a joint input population (the unaltered E=E₂ components use the identity kernel).

The asymptotic slope h(x)/x→1 follows since h'→1. For a positive law the logarithmic Laplace slope −log E[e^(−xY)]/x tends to its support infimum (bound above by using positive mass just above the infimum and below by the support). Therefore inf support of A₂ is A₁. Bounded support above would make its Laplace transform entire. But continue h to real x>x_min=−∫₀^T₀ exp(−E₂/θ)dθ. The value h tends to the finite negative integral for E₁ at x_min, whereas h'→∞, so the derivative of the asserted transform diverges at x_min from the right. By equality of analytic continuations on this real interval that contradicts any finite upper support bound. Conversely, if E₂<E₁, the same derivative yields h strictly convex, making −s₀ A₁ h strictly concave. A log-Laplace transform of a positive measure is convex by Cauchy–Schwarz, so no positive prefactor law can match that lower common barrier.

## A second rate is a direct check of this replacement

At inverse heating rate s≠s₀ the output and original survivors for this component are respectively
    exp[−s₀ A₁ h((s/s₀)x)]  and  exp[−s A₁ h(x)].
Strict concavity of h from the origin gives an output survivor strictly **above** the original for s>s₀ (slower heating) and strictly **below** for s<s₀, for every x>0. Equality only for E₁=E₂ is preserved on mixing with other components, and each strict pointwise sign survives any mixture with positive mass below E₂. This is an exact design comparison at two rates, not a quantitative guarantee against finite error or between general jointly distributed unknown populations.

## Finite prefactor-bound diagnostics

The equivalent prefactor law has mean A₁ h'(0)=A₁ exp[(E₂−E₁)/T₀] and variance −A₁ h''(0)/s₀= (A₁/s₀)(E₂−E₁) T₀⁻² exp[(2E₂−E₁)/T₀] from the finite derivatives at zero. If a physical prior imposes an upper A_max below the stated mean, even initial slopes cannot match. If variance > (mean−A₁)(A_max−mean), then matching the first two dose derivatives with support simultaneously restricted below by A₁ and above by A_max is impossible (integrate (A₂−A₁)(A_max−A₂)≥0). A compact upper bound precludes exact imitation over every open temperature window by the unbounded-support theorem regardless of moments. None of these priors are assigned numerical values for steel. Ordinary TDS interpretation may also be limited by retrapping, lattice diffusion, changing defects, local occupancy, and temperature-history uncertainty, none of which enter this first-order result.

## Reproduce
python3 check.py. The script verifies exact nonnegative-coefficient recurrences through fourteen derivatives at synthetic rational energy parameters; complete monotonicity for every order is the analytic argument above.
