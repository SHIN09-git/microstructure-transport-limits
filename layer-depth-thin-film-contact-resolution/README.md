# When a thin resistive film is electrically indistinguishable from an interface

Author-side checked planar transfer result, not a fit, priority or instrumental validation. Thin layers replacing imperfect lower-conductive interfaces is classical; see [Andreeva–Miszuris](https://doi.org/10.1007/s00161-016-0532-z) and [Javili–Kaessmair–Steinmann](https://doi.org/10.1016/j.cma.2014.02.022). [Onsager et al.](https://doi.org/10.1002/aelm.202400848) infer an electrically defined surface thickness from a cross-plane frequency sweep, larger than the visually inferred SEM layer. The narrow addition here is a fully explicit spatial-mode error, model-pair detection scales, and a cancellation example for complex passive coefficients. It does not say how to fit Onsager's unavailable raw data, or imply their contact interpretation is wrong.

## Exact film versus ideal sheet

A fixed grounded bulk presents known normalized impedance Z_b(q) at its top for lateral spatial wavenumber q. Add either (i) an ideal series sheet R_s, independent of spatial q at the fixed temporal frequency, or (ii) a uniform material film of physical thickness d, normal admittivity a_⊥=d/R_s, and tangential admittivity a_∥. Both films have the same normal resistance R_s at q=0. Consider fixed contact-independent continuum mode gains; an additional unknown q-independent series contact is treated below. The top of a film physically extends above the same underlying bulk, so accurate independent geometric information may of course distinguish the two cases.

Put μ²=q² d R_s a_∥, ξ=Z_b/R_s and φ= tanh(μ)/μ (φ(0)=1; its local expansion is an unambiguous function of μ²). A transfer matrix for voltage and normal current gives
Z_film=(Z_b+R_s φ)/(1+μ² ξ φ),
so that
(Z_b+R_s)−Z_film = R_s [(1−φ)+μ² ξ(1+ξ)φ]/(1+μ² ξ φ).
For example the usual characteristic admittance y=q√(a_⊥a_∥) obeys μ/y=R_s; hyperbolic propagation gives Z_film=(Z_b+tanh(μ)/y)/(1+yZ_b tanh(μ)). For q=0 the two are exactly identical, independent of the physical thickness or tangential coefficient. This zero-mode ambiguity is exact even across temporal frequencies if the two models have the same R_s(ω).

## Sharp positive-model scales and an unknown series offset

For positive real R_s, a_∥, and bounded real 0≤ξ≤M, as small μ>0 the defect is uniformly Θ(R_s μ²). In fact it equals
R_s μ² [1/3+ξ+ξ²] + O_M(R_s μ⁴).
Under an absolute adversarial noise bound ε, the two known hypotheses can fit the same datum when the difference is ≤2ε and have disjoint error intervals when it is >2ε. Thus the threshold order for one fixed nonzero q is ε of order q² d R_s² a_∥. With a film isotropic at the stated fixed sheet resistance, a_∥=d/R_s, so the minimum distinguishable scale in this model is d of order √(ε/R_s)/q. With a fixed a_∥ independent of d, it is instead ε/(q² R_s² a_∥). These are one fixed known-bulk two-hypothesis scales, not a general estimate of geometry or engineering specifications.

If an additional unknown q-independent real series term is allowed to vary between hypotheses, a single q datum can be absorbed into it. Use two known modes and difference them. In particular, including q=0 cancels the nuisance exactly and retains the full film–sheet defect of the nonzero mode; each difference has bounded error 2ε. More generally, for a uniform anisotropic grounded bulk of known thickness, ξ(q)=C tanh(Aq)/q at q>0 with C,A>0, extended continuously at zero. The leading coefficient after writing μ²=q²η with η=d R_s a_∥ tending to zero is proportional to
q²/3 + C q tanh(Aq) + C² tanh²(Aq),
which is strictly increasing on q≥0. Thus any two fixed distinct modes retain order R_s η in their difference, even with that unknown offset. No uniform lower is promised when the modes merge or the bulk is also unknown.

## Complex passivity is not enough for a uniformly quadratic defect

For bounded complex ξ, the same expansion is uniform for small |μ|. If Re ξ≥0, the leading polynomial is bounded away from zero (its two roots are −1/2±i/(2√3), at least distance 1/2 from the closed right half-plane), so the quadratic detection order survives. A shared impedance phase sector of angular width at most π/2 for R_s and Z_b is sufficient for Re ξ≥0. Individual positive real parts alone are not.

In fact choose ξ=−1/2+i/(2√3), R_s=1−4i and Z_b=R_s ξ. Both impedances have strictly positive real parts, and a_∥=1/R_s gives a strictly positive real part of both film admittivities and μ²=q² d real positive. A finite uniform grounded isotropic bulk at the chosen nonzero q can realize this Z_b: for any fixed positive depth D choose complex conductivity tanh(qD)/(q Z_b), with strictly positive real part. The ξ choice satisfies ξ(1+ξ)=−1/3 exactly. Inserting φ=1−μ²/3+2μ⁴/15+O(μ⁶) now gives
(Z_b+R_s)−Z_film = − R_s μ⁴/45 + O(R_s μ⁶).
This exact cancellation is at a fixed spatial mode and temporal phasor with the stated complex impedances. It is not generic, does not assert cancellation at all modes, and need not occur for an RC-only interface in a common phase cone. It shows why a detectability argument assuming only passivity must not discard the complex coefficient.

Run `python3 check.py | cmp - replay.txt` for exact rational algebra of the cancellation and fourth-order coefficient, plus a positive real coefficient check. No device data is used.
