# A covering layer changes the detection scale of a buried finite film versus a contact sheet

Author-side checked positive-real scalar comparison; no experiment, independent review, or priority claim. [Thin imperfect interfaces](https://doi.org/10.1016/j.cma.2014.02.022) and [Fourier depth penetration](https://doi.org/10.1088/0266-5611/15/2/011) are established. This note derives the **joint sharp** detectability scale when a fixed resistive sheet and an electrically matched finite film are both beneath a common conducting cover. The result is stronger than a single spatial-mode estimate for an exposed film ([predecessor](../layer-depth-thin-film-contact-resolution/README.md)): it gives both an upper bound over every accessible spatial mode and the scale of a mode attaining that order. The coefficients are real positive here; the complex cancellation in the exposed-film note remains a distinct limit.

## Model and joint result

Let R_s>0 be a fixed series sheet resistance, and compare replacing it with a finite film of thickness d, normal coefficient d/R_s and tangential coefficient a_∥>0. Let η=d R_s a_∥ (dimension length²). Immediately below either is the same finite grounded bulk with positive spatial gain Z_b(q) and 0≤Z_b(q)≤M R_s uniformly on q≥0 (satisfied with suitable M by a uniformly coercive finite grounded slab). Immediately above either is the same isotropic real cover of conductivity a>0 and thickness ρ≥0. The model compares identical bulk and cover pieces and allows the material film to extend the total geometry by d; precision microscopy or externally prescribed total thickness is extra information. Let D(q) be the absolute cover-top impedance difference at lateral wavenumber q and Q the largest sampled wavenumber. For real positive parameters, 0≤ρ≤aR_s, η>0 and Q>0,
sup_{0≤q≤Q} D(q) ≍ R_s min{1, η Q², η/(a R_s ρ)}.
The last quantity in the minimum is omitted when ρ=0 and the second is omitted when Q=∞. The two-sided constants depend only on the uniform loading ratio bound M. A mode of order
q_* = min{Q, η^−1/2, (a R_s ρ)^−1/2}
attains the lower order. For a discrete periodic array the upper holds for all modes, and the lower holds with comparable constants when a positive available mode lies in [q_*/2,q_*]; continuum or sufficiently fine spatial modes are assumed in the displayed supremum. This does not equate electrically accessible modes with those realizable by a particular electrode array.

## Exact identities and sharp bounds

The lower loads for the cover are Z_s=Z_b+R_s and Z_f the real film transmission formula. With μ=q√η, ξ=Z_b/R_s, φ=tanh μ/μ, the exposed-film formula gives
Z_s−Z_f = R_s [(1−φ)+μ² ξ(1+ξ)φ]/(1+μ² ξ φ).
It is always nonnegative and bounded by C_M R_s min(1,μ²) using Z_f>0, ξ bounded and 1−φ≤C μ² (for μ≥1 the cap suffices). If μ≤1, also 1−φ≥c μ²: its ratio by μ² extends to 1/3 at zero and is continuous positive on (0,1]. The denominator ≤1+M on that range, giving the matching lower, regardless of the detailed grounded-bulk response.

For a cover loaded by Z below, the upper gain is (Z+tanh(qρ)/(a q))/(1+a q Z tanh(qρ)); the q=0 formula follows by continuity. Subtract the responses for the two loads to obtain the **exact** factor
D(q) = (Z_s−Z_f) sech²(qρ) / [(1+a q Z_s tanh(qρ))(1+a q Z_f tanh(qρ))].
It implies both simple upper bounds C R_s and C R_s ηQ². For the cover term use only the sheet-side denominator and Z_s≥R_s. If qρ≤1, tanh(qρ)≥c qρ, so D≤C R_s ηq²/(1+c aR_s ρq²)≤C η/(aρ). If qρ>1, bound sech²≤4e^(−2qρ), tanh≥tanh 1, and the same sheet denominator by c a R_s q. This gives D≤C (η/a)q exp(−2qρ)≤C η/(aρ). For the lower at q_*, both μ≤1 and q_*ρ≤√(ρ/(aR_s))≤1, and both denominator factors are bounded above by 1+(M+1) a R_s ρ q_*²≤M+2. The exposed-film lower times the uniformly positive cover factor proves the claim.

## Interpretation

With all continuum modes available, the cover transition is ρ≈η/(a R_s), **not** merely the exposed-film lateral length √η. In the isotropic film family a_∥=d/R_s, it occurs at ρ≈d²/(a R_s). If the cover is much thicker than this but still ρ≤aR_s, the best possible model-pair impedance separation is of order η/(aρ), even with arbitrarily fine modes. For a fixed cover this tends to zero as the film disappears, and a mode near 1/√(aR_sρ) is preferable to using arbitrarily high modes. In the weak-cover regime the limitation may instead be the available maximum Q. A deterministic voltage-noise comparison for these two fixed alternatives is a separate step: whenever the supremum is ≤2ε the entire modal readout can be made identical by midpoint errors, and whenever a measured mode exceeds 2ε its two error intervals do not overlap. This is not a general parameter-estimation theorem or fabrication specification. The estimate shows why adding arbitrarily fine patterned modes does not necessarily distinguish physically different subsurface interpretations of the same normal resistance.

Run `python3 check.py | cmp - replay.txt` for exact checks of the three-way scaling and the cover Möbius secant with rational hyperbolic inputs. Neither a laboratory device nor a real sample is represented.
