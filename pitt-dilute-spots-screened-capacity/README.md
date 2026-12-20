# Dilute kinetic spots: a uniform-frequency crossover from Robin capacity to local area

Analytic note, author self-check, in the periodic planar diffusion setting of the [bounded-rate rescaling law](../pitt-periodic-interface-patch-scale/README.md). Here rates may grow unbounded as the spots shrink, a different regime. [Plunkett and Lawley](https://doi.org/10.1137/23M1573422) derive trapping rates for dilute partially reactive patches, [Grebenkov and Maurette](https://doi.org/10.1103/mtgh-d591) analyze the static reactive capacitance of a flat patch, and [boundary homogenization with strong reactions](https://doi.org/10.1007/s00033-022-01869-8) includes critical patch radius scaling. We use their distinctions as prior context; the result here is a direct cell calculation retaining the **positive real Laplace frequency**, including screening at the patch scale and an explicit error uniform in the frequency. No general curved-wall homogenization, synthesis guidance, stochastic application or experimental validation is asserted.

## Geometry and output

Take a 3D half-space or a slab of fixed thickness H with sealed back, diffusivity D>0, with a periodic square front lattice of pitch 1/m. Each cell has the same shape rP centered inside it, where P is a fixed bounded Lipschitz planar set of positive area and r is a physical dilation length; the radius is r only for a unit disk P. Active rate k>0 is constant on the patch and the rest of the face is sealed. Let a=m r tend to zero so patches do not crowd; write
```
β=k r/D,      χ=r sqrt(s/D),       γ=sqrt(s/D)/m=χ/a,     s>0.
```
Let W_m(s) be the positive real Laplace-scaled reacting flux per total area for unit uniform reservoir step. Let t0(s)=sqrt(Ds) for a half-space and sqrt(Ds)tanh(H sqrt(s/D)) in the slab. Define the **screened reactive resistance**
```
R_(χ,β)(P) = inf_(f≥0, ∫_P f=1) {
 ∫_P∫_P exp(−χ|u−v|)/(2π|u−v|) f(u)f(v) du dv
 + β^(-1) ∫_P f² }.
```
The infimum is over L² densities for finite β. At χ=0 this is the usual energy reciprocal of the local static reactive capacity in this normalization. The periodic response satisfies
```
1/W_m(s) = 1/t0(s) + R_(χ,β)(P)/(D m² r) + O(1/(D m)).
```
The absolute error constant is uniform for all real s>0 and finite k>0, for sufficiently small a, with fixed P,H,D. For γ≥1 a stronger estimate, which includes the **mean mode in the local term**, is
```
1/W_m(s) = R_(χ,β)(P)/(D m² r) + O(exp(−c γ)/(D m)),
```
where c depends on the fixed slab width and patch separation (half-space has no back correction). This avoids subtracting two inaccurate terms at very high frequency.

## Proof of the uniform estimate

On the unit-period cell trace let j be the flux, supported on aP, and write T_m for the slab/half-space Dirichlet-to-Neumann multiplier. The concentration trace is T_m^−1 j, and on the patch j/k=1−T_m^−1j. Normalizing j to have integral 1 gives the exact quadratic minimum
```
1/W_m = inf_(g≥0, support in aP, ∫g=1)
           [<g,T_m^−1 g> + ||g||₂²/k].
```
The physical normalized flux is nonnegative by maximum/comparison and satisfies the unconstrained mass-minimizer equations; positivity legitimizes uniform errors estimated by mass, regardless of density concentration near patch edges. The constant Fourier mode contributes exactly 1/t0.

For n nonzero the half-space inverse symbol is (Dm)^−1[(2π|n|)²+γ²]^−1/2. In the finite slab this is multiplied by coth(Hm sqrt((2π|n|)²+γ²)); the difference is absolutely summable of total O(exp(−c H m)/(Dm)) uniformly in γ≥0. The nonconstant periodic kernel before the factor 1/(Dm) equals
```
(1/sqrt π) ∫_0^∞ t^(-1/2) exp(−γ²t) [P_t(x)−1] dt,
```
where P_t is the unit-period heat kernel. For |x|≤1/4 subtract the Euclidean kernel exp(−γ|x|)/(2π|x|), represented by the same integral with planar heat kernel p_t. The residual is uniformly bounded for all γ≥0: at small t, periodic images away from 0 are Gaussian-small and −1 is integrable; at large t, P_t−1 decays exponentially and p_t is O(1/t). This proves the claim about the local singular kernel without taking a frequency-dependent limit inside the infimum. On aP, use g(x)=a^−2 f(x/a); the singular quadratic term scales by 1/(Dm a), screening becomes aγ=χ, and the local penalty becomes 1/(ka²)=β^−1/(Dm a). The bounded remainder contributes at most O(1/(Dm)) for every probability density g. Taking the minima on both sides preserves this absolute error.

For γ≥1 use the **full** periodic half-space kernel, the periodization of exp(−γ|x|)/(2π|x|). On the patch, all nonzero images together are O(exp(−cγ)); the local image gives the same form and already includes the mean. The back correction, now with n=0 included, is bounded by an exponentially small sum O(exp(−cγ)/(Dm)) using m≥1, H fixed. This proves the second estimate.

## Implications and scope

- At fixed s, a critical sequence m²r→L∈(0,∞), β→β0∈(0,∞) gives the ordinary effective Robin rate D L/R_(0,β0)(P), in series with the macroscopic 1/t0. For finite β, continuity of R follows from the uniform Lipschitz bound of the screened kernel in χ for probability masses and the L² control at minimizing sequences under positive β^−1. The leading coefficient is not generally k times area fraction: access resistance remains of the same order.
- At χ=O(1)>0 along a shrinking-patch sequence, screening changes the local capacity, independent of the frequency of the coarse cell. At χ→∞, **uniformly in positive β**,
```
R_(χ,β)(P) ~ (1/χ+1/β)/|P|.
```
For the upper bound use the uniform density and ∫ on the plane of the screened kernel =1/χ. For the lower, the reaction term is ≥1/(β|P|). For the spatial term test its Fourier quadratic energy against any smooth ψ≥1 on P. By Cauchy–Schwarz, χ times this energy is at least the inverse of (2π)^−2∫ sqrt(1+|ξ|²/χ²)|ψhat|² dξ, uniformly over the probabilities. First send χ→∞, then choose such ψ with ||ψ||₂² arbitrarily close to |P| by Lipschitz regularity. This proves the uniform equivalence. The stronger full-kernel error remains relatively negligible there since γ=χ/a and a tends to zero. Thus at the very short penetration regime the leading flux reduces to the **actual patch area fraction** times the local flat-interface transfer, a different observable from the static reactive capacity. All asymptotics are for the model's positive-real Laplace transfer, not for a practical frequency band or a nonlinear synthesis protocol.

## Replay

`python3 check.py | cmp - replay.txt` independently integrates the known overlap area of two unit disks to check the screened energy of a uniform test density, compares with rigorous elementary upper/lower bounds, and verifies the normalization of the critical geometric terms. It is a test-density calculation, not a numerical solver for the Robin capacity minimizer.
