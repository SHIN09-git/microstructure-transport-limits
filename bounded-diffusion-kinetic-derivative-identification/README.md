# Infinitesimal local kinetic sensitivity resolves all three ideal geometry families

Author self-check and ideal small-signal research, not new data, peer review or priority. The individual bounded diffusion kernels and local series resistance are standard in [Song–Bazant](https://doi.org/10.1149/2.023301jes). We start from the [full-curve zero-kinetics classification](../bounded-diffusion-geometry-equivalence/README.md); [positive fixed calibrated resistance](../bounded-diffusion-local-kinetic-uniqueness/README.md) handled slab and sphere only. Here the observable is the transfer and its first derivative in a **local** resistance parameter at zero. The derivative yields both exact separation with cylinders present and a single scalar controlling the slab area.

Assume common known D=c²>0 and identical concentration conversion, ideal independent parallel slab/sphere/cylinder channels with area measures m_1,m_3,m_2 on τ=R/c in a compact window [a,b]⊂(0,∞). Give each channel the same area-normalized series resistance γ before summing, holding all geometry, active areas and diffusivities fixed. Let y_j(x,τ)=c x F_j(τx) be local diffusion-only admittance, x=sqrt(s)>0. Two exact mathematical data functions are

    Y0(x²)=sum_j ∫ y_j dm_j,
    G(x²)=−∂_gamma Y_gamma(x²)|_(0+)=sum_j ∫ y_j² dm_j.

The derivative follows by differentiating y/(1+γ y), uniformly for fixed x and compact τ window. This is not the derivative price of an external electrode-level series element; that would yield Y0² and no new information.

## Project out identifiable components, then recover slab

From Y0, the [baseline theorem](../bounded-diffusion-geometry-equivalence/README.md) gives cylinder area m_2 and signed effective sphere area η=m_3+2D2 m_1−m_1 (normalization converted by known c). Subtract their known contributions from G:

    H(x²)=G(x²)−∫ y_2(x,τ)^2 dm_2−∫y_3(x,τ)^2 dη
          = (1/2) ∫ (y_1(x,τ)−y_3(x,τ))² dm_1.

Indeed 2y_3(x,2τ)=y_1(x,τ)+y_3(x,τ), so the quadratic residual kernel is exactly half the squared difference. For t=τx define φ(t)=1/t−2/sinh(2t); then y_1−y_3=c x φ(τx). Use the classical Euler product

    2t/sinh(2t)=product_(m≥1) (1+4t²/(pi² m²))^(-1).

It follows that φ(t)=sum_(k≥1) (−1)^(k+1) b_k t^(2k−1) near zero with every b_k>0: expand each geometric reciprocal (inside |2t|<π), all contributions of prescribed even degree have exactly the same sign, the first factor already contributes strictly, and coefficient sums converge by the summable squared inverses. Squaring φ does not introduce cancellation at fixed degree. Consequently the Taylor coefficients of H in x² determine all moments ∫τ^(2j) dm_1, j≥1. Since λ=τ² dm_1 pushed forward by τ² is a compact positive measure away from zero with all moments determined, m_1 is unique, and m_3=η−2D2 m_1+m_1. This proves exact separate identification of all three area distributions.

## One targeted low-frequency sensitivity can constrain slab area

Since φ(t)=(2/3)t+O(t³), the first nonzero residual coefficient is

    lim_(s↓0) H(s)/s² = (2c²/9) ∫τ² dm_1.

Let M2 be the extracted moment. It is zero if and only if no slab area is present, and M2/b²≤m_1(total)≤M2/a². These bounds require baseline knowledge (including the inverse-power tails in sqrt(s) used for cylinders) and the chosen τ window, not a single raw device sample.

For fixed x, a small finite γ estimates the derivative with deterministic bias bounded by γ sum_j ∫y_j³ dm_j because y/(1+γy)=y−γy²+γ²y³/(1+γy). Two raw additive ε errors can contribute up to 2ε/γ, giving a conditional pointwise O(sqrt(ε)) differentiation scale if the cubic bound is known. This is not a noise guarantee for the subsequent separation or analytic moment extraction. Local changes to γ that also change active area, diffusivity, double layer, or thermodynamics invalidate the derivation.

Run `python3 check.py | cmp - replay.txt`. Checks exact first Taylor signs and the isolated square kernel with rational exponential substitution.
