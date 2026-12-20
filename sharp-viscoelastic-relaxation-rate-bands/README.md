# Shape-independent exclusion and sharp realizability of relaxation-rate bands

Author-checked research note; not peer reviewed. This sharpens the [multi-rate support enclosure](../multiple-viscoelastic-rates-intrinsic-residues/README.md). The model is quasistatic compatible-field homogenization with a relaxed positive tensor C₀ and positive amplitudes M_j at fixed distinct local rates r_j. The result needs no geometric regularity or phase arrangement prior. It is about possible spectral support, not lower bounds on measured strength or uniform distinguishing experiments.

Assume known pointwise Loewner intervals a_j C₀≤M_j≤b_j C₀, with 0≤a_j≤b_j. At a candidate relaxation rate λ>0 away from every r_j define the two real bounds

    l(λ)=1+Σ_{r_j<λ} a_j λ/(λ−r_j) − Σ_{r_j>λ} b_j λ/(r_j−λ),
    u(λ)=1+Σ_{r_j<λ} b_j λ/(λ−r_j) − Σ_{r_j>λ} a_j λ/(r_j−λ).

If l>0 or u<0, **no effective relaxation spectrum can occur in a neighborhood of λ** for any material satisfying the intervals. Conversely if l<0<u, a passive scalar two-layer laminate in the allowed class has a strictly positive extrinsic spectral atom at exactly λ. Thus every strict interior rate allowed by these interval sign bounds can really occur; an improvement requires more than the given Loewner intervals. When at least one interval has a_j<b_j, every equality endpoint l=0 or u=0 away from the r_j that is admitted by the sign test is a limit of such strict rates, not necessarily itself an atom.

### Exclusion and resolved band gaps

At s=−λ the local signed tensor obeys l C₀≤C_local(−λ)≤u C₀. If either accepted sign is uniform, the compatible operator is invertible at this real point by coercivity (multiply by −1 when negative). Analytic perturbation gives an open complex neighborhood with an analytic homogenized transfer. The positivity of its spectral representation then excludes support there. In particular if Σ M_j≤b C₀, the support away from the intrinsic rates lies inside

    ⋃_j [r_j/(1+b), r_j].

Indeed outside this union every r_j>λ satisfies λ/(r_j−λ)<1/b when b>0, so the sum of the negative contributions is bounded by a strict fraction of C₀, while the terms from r_j<λ are nonnegative. The case b=0 has no nonconstant stiffness. Unlike one global min/max interval, the union can certify large exact gaps between separated local rates.

### Sharp scalar witness

Set scalar C₀=1 in both layers. Choose the amplitude endpoints in layer L and layer U to attain l and u at s=−λ: when r_j<λ use a_j in L and b_j in U, and reverse these choices for r_j>λ. Their modulus functions c_L(s),c_U(s) are positive for real s>0. The normal effective modulus is c_L c_U/[f c_U+(1−f)c_L], with L-layer fraction f. At s=−λ choose f=−l/(u−l)∈(0,1). The denominator vanishes and the numerator l u<0 is nonzero. The denominator has strictly positive derivative there, since each nonzero amplitude contributes M_j r_j/(s+r_j)^2 and at least one is nonzero. Therefore the pole is simple with strictly negative residue, giving a strictly positive effective relaxation atom. This witness uses the given interval class, not a preassigned pair of phases. For endpoint closure, l and u on each open rate gap have fixed amplitude selections and decrease with λ. At a zero of either bound its derivative is strictly negative (some amplitude must be nonzero for a zero), and if any interval is nontrivial the other bound is strictly separated. Thus the appropriate neighboring λ's satisfy the strict inclusion.

Example: r=(1,4), a=(1,1), b=(3,3), λ=5/2. Then l=−7/3 and u=13/3. The phases have amplitudes (1,3) and (3,1), and f=7/20 gives the exact pole. This rate is not present locally. Classic microstructure-dependent spectral bounds provide the broader context ([Cherkaev](https://doi.org/10.1098/rsta.2019.0106)); the laminate realization here concerns the signed static intervals of this multiple intrinsic-rate class.

Replay: python3 check.py | cmp - replay.txt.
