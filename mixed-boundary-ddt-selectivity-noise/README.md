# Noise versus selective diffusion contrast in a calibrated two-test design

Research note, author checked, not peer reviewed. In the [two-test mixed planar diffusion model](../mixed-boundary-ddt-calibrated-perturbation/README.md), exact measurements under unequal known type-specific scalings resolve the boundary populations. We now quantify the accuracy needed to estimate the **total blocking conductance weight** when the two perturbations become nearly common. The result is an ideal continuum normalized-admittance guarantee, not a calibrated experiment, a robustness theorem for unknown scalings, or particle-count inference.

Let the base physical time support [a,b] and positive total-weight bound be fixed. Divide and rescale the second experiment by its known transmissive factors as in the preceding note. The remaining relative blocking dilation is r>0, relative weight factor γ>0, and define calibrated selectivity
```
Δ = |log r| + |log γ|.
```
Take Δ>0 at most a fixed small constant, with the transmissive factors also fixed or bounded above/below away from zero. The two raw spectra over fixed windows including low positive frequency have sup normalized error δ. There are uniform exponents and constants (independent of δ and small Δ) such that the total blocking minimax error has upper bound
```
C min{1, (δ/Δ)^c}.
```
If b>4a, so a single exact spectrum has compatible distinct populations, there is also lower bound `c_0 min{1,(δ/Δ)^C_0}` with the same scaling variable and possibly different powers. The lower compares positive measures with the same total transmissive weight and exactly identical first spectrum, which is not simply a perturbation of the baseline calibration parameter. We do not identify exact exponents.

## 1. Normalized analytic band and usable moments

The effective difference between the normalized second experiment and the first is the T-transform of
```
ζ=(γ D_r−I)(D_4−I) μ_B.
```
Write it directly as an integral of the double difference in the kernels. For |s| in a fixed small common complex disk, the integral is uniformly O(Δ), since T(sτ) and its time derivative are bounded on the needed compact support and `γ D_r−I` changes both amplitude and log time by O(Δ). This argument applies to spike measures too; total variation of D_r μ−μ need not be small. The normalized difference curve therefore has analytic bound independent of Δ after division by Δ, and its observed error is at most Cδ/Δ on a common positive low-frequency interval (rescaling the experimental frequency window by the known p just reduces the joint subinterval by a bounded factor). Repeat the elementary interpolation and Cauchy estimate of the [separated-mass theorem](../mixed-boundary-ddt-separated-mass-noise/README.md) on this normalized curve. For two feasible models we obtain
```
|Δmodel ∫τ^j dζ| ≤ C Δ (δ/Δ)^α K^j,
```
for fixed α>0, K, uniformly as δ/Δ→0. Here Δmodel denotes a difference between two models at the **same** calibrated r,γ, not a change in selectivity.

For j≥1 the moment factor is
```
∫τ^j dζ = (γ r^j−1)(4^j−1) ∫τ^j dμ_B.
```
It can have a resonance at one positive integer (and the zeroth moment vanishes identically). Set A=log γ, B=log r. If B=0 or A and B have the same sign, every j≥1 has |A+B j|≥Δ. If they have opposite signs, put j_*=−A/B>0 and select the parity opposite to a nearest integer to j_*. Every positive j of that chosen parity satisfies u=|j−j_*|≥1/2. Then `Δ=|B|(1+j_*)≤|B|(1+j+u)≤(2j+3)|B|u`. Thus on the retained parity, `|γ r^j−1|≥c Δ/(1+j)` for bounded small Δ in all cases, using |exp(t)−1|≥c min{1,|t|}. This removes the isolated resonance without requiring a calibration-dependent choice of potentially badly spaced moment orders. Division yields usable blocking moment discrepancies ≤C(δ/Δ)^α (1+j) K^j.

On [a,b], approximate the constant function 1 by polynomials using only that parity of positive moments. For the odd case use τ P(τ²), approximating t^(−1/2) by P; for the even case use τ² P(τ²), approximating 1/t. On [a²,b²] both approximands are analytic in a disk centered at the midpoint with radius strictly between the half-width and the distance to zero. Their Taylor polynomials give geometric approximation errors, and their coefficients after returning to τ have exponential weighted-norm growth, by the binomial theorem for translation. The harmless polynomial factor (1+j) can be absorbed into that exponential. Balancing this degree at a constant multiple of log(Δ/δ) proves the stated upper bound when δ/Δ is small, while the population diameter handles the rest.

## 2. Lower over exact baseline aliases

When b>4a, fix a nontrivial compact subinterval [u,v] strictly inside [a,b/4]. For each n, choose a real signed measure σ of TV at most one on [u,v] annihilating τ,τ²,…,τ^n, with total mass magnitude at least c q_0^n for some 0<q_0<1. Indeed the best uniform error approximating 1 by polynomials of degree ≤n that vanish at zero is the reciprocal Chebyshev exterior factor `1/|T_n(−(u+v)/(v−u))|`: subtract the candidate from 1 and use the Chebyshev extremal bound at zero, attained by the normalized Chebyshev polynomial. The dual distance functional is a signed measure by Hahn–Banach and Riesz as in the [gap-scale lower](../mixed-boundary-ddt-gap-exponent-scale/README.md).

Use a fixed small multiple of σ as the difference in blocking populations and σ−D_4σ as the difference in transmissive populations. Taking Jordan parts realizes both by nonnegative populations under the fixed mass cap. Their baseline effective signed measures agree exactly and their transmissive total weights agree. In the second test, after known normalization, their spectral difference equals the integral against σ of
```
H_s(τ)= γ[T(4rsτ)−T(rsτ)] − [T(4sτ)−T(sτ)].
```
Uniformly on each fixed compact physical frequency band, H_s/Δ is analytic and uniformly bounded on a small fixed complex disk around the midpoint of [u,v] lying in Re τ>0, with radius greater than its half-width. This follows from the kernel and derivative Lipschitz estimate in r,γ on that disk, since for imaginary s the poles in τ are on the imaginary axis. One may take the disk slightly larger and use compactness; also H_s(τ)/τ has the same scaled boundedness there. Approximate H_s(τ)/τ by a degree-(n−1) Taylor polynomial on [u,v]; multiply by τ to obtain a degree-n approximation to H_s with no constant term and sup error ≤CΔ q_1^n, q_1<1 fixed. That polynomial integrates to zero against σ, so the same bound holds for the entire second-band discrepancy.

Choose n a sufficiently large constant times log(Δ/δ) (with fixed additive slack), to make midpoint spectra feasible. The total blocking discrepancy is at least c q_0^n, giving the asserted lower power when δ/Δ is small. When δ/Δ is bounded below, take a fixed finite n large enough to give a positive fixed discrepancy and spectral difference below the error budget. This proves the contrast scaling. In particular a selective perturbation of the same scale as or smaller than the measurement error cannot generally identify the hidden weight to arbitrarily small uniform accuracy, even though every fixed nonzero calibrated perturbation resolves the noiseless ambiguity.

## Replay

Run `python3 check.py | cmp - replay.txt`. It checks moment-factor arithmetic and the exact parity resonance exclusion over rational log parameters, as well as the normalized Chebyshev factor. The theorem relies on known selectivity and does not treat calibration uncertainty in r or γ as data noise.
