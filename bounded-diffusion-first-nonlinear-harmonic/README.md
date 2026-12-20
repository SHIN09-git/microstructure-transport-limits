# If the second harmonic is blind, which higher harmonic breaks the diffusion geometry alias?

Author self-check; ideal theory rather than experimental recommendation, validation or priority. Extends the [linear-aliased geometry and second harmonic](../bounded-diffusion-nonlinear-geometry-identification/README.md) in the same parallel bounded-diffusion model known from [Song–Bazant](https://doi.org/10.1149/2.023301jes) and the broader nonlinear EIS program (e.g. [Kirk et al.](https://arxiv.org/abs/2209.03961)).

Use common scalar material law D(C_base+u) with D0>0 in all members of the exact linearly aliased pair, prescribed common active-boundary concentration, no interface kinetics/capacitance, and the same small first-order input. Suppose

    D(C_base+u) = D0 + D_q u^q + O(u^(q+1)),    q≥1, D_q≠0,

with all lower derivatives zero. Here D_q is the power-series coefficient, not the q-th derivative. Set m=q+1. Then the first m-th-order material nonlinear transfer is present in the m-th harmonic, and it distinguishes the linearly identical mixed slab/small-sphere electrode from the large-sphere electrode:

    ΔQ_m(s) = −8 K_m D_q A0 R^7 s^4 /(2835 D0^4) + O(s^5),
    K_m = m(m−1)(2m−1)/3.

Here Δ is mixed minus large, each of the two mixed geometry families has active area A0, and R is the small-particle radius or slab half-thickness. The formula uses a complex first-order boundary amplitude and divides the m-th harmonic by its m-th power. Real sinusoidal conventions can add known amplitude factors. In particular D1=0 is not evidence of a fundamental ambiguity if a higher material derivative is nonzero; e.g. D2≠0 gives m=3 and K_3=10.

## Single general derivation

Let U_s solve homogeneous linearized diffusion (s−D0Δ)U_s=0 with active boundary 1 and inactive no flux. Below order m the evolution is linear (apart from a prescribed common boundary conversion). At order m, (ms−D0Δ)V=(D_q/m)Δ(U_s^m). Set W=V+(D_q/(m D0))U_s^m. The source for W is D_q s U_s^m/D0 and the boundary value is D_q/(m D0), besides any given boundary conversion. Applying Green's identity against U_(ms), the normalized flux coefficient is

    Q_m(s) = (D_q/(m D0))Q(ms) − (D_q s/D0)∫ U_(ms) U_s^m.

A common separately prescribed nonlinear concentration input adds only a common boundary coefficient times Q(ms), which cancels for the alias. Lower-order conversion terms cannot enter the first bulk nonlinear term at degree m, because U_s^m at that degree uses only the linear field. For a real small sinusoid the m-th harmonic coefficient of that product depends on its positive-frequency first-order factor, giving the same normalized result.

Write U_s=1+s w+s² v+s³ z+… as before, with v=(D0Δ)^(-1)w and z=(D0Δ)^(-1)v in homogeneous mixed boundary conditions. Equality of complete Q fixes the volume and ∫w,∫v,∫z. It also fixes ∫w²=∫v and ∫wv=∫z by self-adjointness. In the s³ coefficient of U_(ms) U_s^m, the only other term is [binom(m,3)+m binom(m,2)] w³. This is K_m. Using Δ∫w³=8 A0 R⁷/(2835 D0³) from the explicit slab/sphere cube integrals gives the formula.

## Consequences and limits

For real-analytic D near the base state, the two specimens are locally indistinguishable under every sufficiently small concentration waveform **if and only if D is locally constant**, assuming common boundary conversion and no extra dynamics. If D is constant, the material system is linear in boundary concentration and its complete response is already equal: passing the same nonlinear time signal into both does not change that equality. If it is nonconstant analytic there is a first nonzero coefficient D_q, and a suitable small-amplitude harmonic and frequency separates them as above. Smooth but nonanalytic flat laws are not held to this iff. Higher amplitudes or nonlinear interfacial voltage equations with independent parameters are outside the ideal scope.

The same first nonzero nonlinear harmonic can replace the second harmonic in the [compact-mixture identification argument](../bounded-diffusion-nonlinear-geometry-identification/README.md) when D_q is common and known. Subtract cylinder area and the signed effective sphere from linear data as there. In normalized variable t=R sqrt(s/D0), the residual slab kernel is nonzero with leading coefficient −8 K_m t⁷/2835; at large positive t it is O(1+t) because all U profiles are between 0 and 1 and the linear kernels bounded. The same Mellin strip and compact-support transform uniqueness then identify the slab area, hence both other families. This does not imply a usable high-harmonic signal in a laboratory; it shrinks as the m-th power of the weak driving amplitude and can be contaminated by distinct interfaces.

Run `python3 check.py | cmp - replay.txt`. Exact rational radial inverse-Laplacian checks calculate the first nonzero coefficient directly for six harmonic orders.
