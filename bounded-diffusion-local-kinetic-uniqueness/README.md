# Known local exchange resistance restores slab/sphere identification

Author self-check; mathematical idealization, not measured-cell validation or priority. This is a targeted follow-up to the [exact ideal mixed-geometry counterexample](../bounded-diffusion-geometry-equivalence/README.md). The primary bounded-diffusion literature [Song–Bazant, JES](https://doi.org/10.1149/2.023301jes), Figure 2 and equations around their local charge-transfer term, already uses series local kinetics and parallel particle contributions. The question here is specifically whether a common finite local resistance removes the exact slab/sphere ambiguity in an otherwise unrestricted compact size mixture.

Assume slab and sphere only, common known D>0, common nonzero area-normalized local series resistance γ>0, no separate capacitive or other elements (or exactly removed), independent parallel channels with one imposed external potential-like variable. Let c=sqrt(D), x=sqrt(s)>0 for the mathematical real Laplace ray, τ=R/c in a known compact window away from zero, and use **area** measures m_1,m_3. Diffusion-only admittances are y_1=c x tanh(τx) and y_3=c x(coth(τx)−1/(τx)). The local transfer including exchange is f_γ(y)=y/(1+γ y), integrated over area before inversion to impedance. A single series resistance common to the **whole electrode**, applied after the parallel sum, would not have the same effect.

**Result.** Exact transfer for all real s>0 uniquely determines both area distributions separately, in contrast to γ=0. As usual the diffusion response is analytic at positive imaginary frequencies, so exact values on a nontrivial frequency interval also imply uniqueness. This uses analytic continuation and arbitrarily high algebraic/exponential orders; it is not a robust noisy inversion claim. The same exact uniqueness holds if D is known but constant γ is initially unknown, as long as the total active area is nonzero.

## Separate sphere shape from the plateau approach

Set b=1−γc/τ for sphere area and b=1 for slab area. For x→∞ the slab admittance differs from c x by O(x exp(−2τx)), and sphere admittance from c x−c/τ by the same bound; constants are uniform on the assumed window. Substituting into f_γ gives

    Y_gamma(x²) = A/γ − (1/γ) ∫ (γc x+b)^(-1) dm(b) + O(x exp(−2τ_min x)),

where A is total area and m the combined pushforward. For x sufficiently large all linear reference admittances are positive, and the absolute derivative of f_γ there is ≤1, justifying the residual. Every algebraic coefficient after subtraction supplies one moment of compactly supported m. These moments determine m uniquely. Since sphere b is strictly below 1, atom b=1 is exactly total slab area, and b↦τ is invertible on sphere support: all sphere area is recovered. If γ is unknown, the leading constant A/γ and negative x^-1 coefficient A/(γ² c) give γc as their ratio, so known c suffices. With neither c nor A calibrated there is a genuine common scale ambiguity: c↦k c, R↦kR, γ↦γ/k, area↦area/k leaves the response (and active volume) unchanged. This is a continuum area-measure symmetry, not a guarantee of integer particle counts at every k.

## Recover the remaining slab distribution

Subtract the known sphere transfer. Put q=exp(-2τx), and r(x)=(γ c x−1)/(γ c x+1) with |r(x)|<1. The slab local transfer is

    f_gamma(c x tanh(τx))
      = c x/(1+γ c x) * [1 − (1−r(x)) q/(1−r(x)q)].

Slab response together with its known area yields H(z)=∑_(k≥1) r(z/2)^(k−1) L(k z), with z=2x and L the Laplace transform of slab area. If two slab distributions yield identical data, take their signed difference and use H=0. For z≥z0 define M=sup e^(τ_min z)|L(z)|<∞. Then

    e^(τ_min z)|L(z)| ≤ M ∑_(k≥2) exp(−(k−1)τ_min z0).

Take z0 large enough that the geometric sum is <1. Hence M=0 and L vanishes on a ray, giving equality of the measures by Laplace uniqueness. It also gives exact Neumann inversion in this weighted space; it does not establish good conditioning at finite high frequency with raw data errors.

## Explicit witness: exact splitting but possible very small signal

For the earlier equal-area ideal alias, put a=y_slab(τ), b=y_sphere(τ), m=(a+b)/2=y_sphere(2τ). Per common area weight the finite-local-kinetics contrast is

    2 f_gamma(m) − f_gamma(a) − f_gamma(b)
      = γ(a−b)² / (2 (1+γa)(1+γb)(1+γm)) > 0   (real s>0).

Positivity is strict because tanh(t)−(coth(t)−1/t)=1/t−2/sinh(2t)>0 at t>0. At fixed s it is O(γ) as γ→0, at fixed τ,γ as x→∞ it is asymptotic to 1/(2γ² c τ² x³), and low s gives 2γ c² τ² s²/9, from the small-argument kernel series. Thus exact discrimination does not imply a practical noise margin, and this does not cover mixed cylinders, particle-dependent exchange, uncertain electrolyte dynamics, or diffusion outside the traced shapes.

Run `python3 check.py | cmp - replay.txt` for exact rational check of the alias split and slab generating-function identity at selected parameters.
