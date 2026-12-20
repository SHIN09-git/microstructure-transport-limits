# Calibrated finite drainage impedance can remove the normal-only Biot ambiguity

Author self-check. This is a mathematical protocol in a homogeneous isotropic quasistatic Biot half-space with shear-free surface, elastic frame, and fixed **known spatially uniform hydraulic conductance at the surface**; it is not a tested membrane, apparatus, or finite-size contact experiment. It extends the [fully drained or sealed equivalence result](../poroelastic-mixed-drainage-exact-alias/README.md) and [finite spatial normal spectrum identification](../poroelastic-finite-spatial-readouts/README.md). In the closest forward near neighbors, [Lin (2020)](https://doi.org/10.1016/j.ijsolstr.2019.11.020) and [Liu and Wen (2024)](https://doi.org/10.1016/j.jmps.2023.105532) treat variants of the permeable/impermeable indenter problem. Here the extra knob is a known conductance in flux/pressure units, not merely a boundary type or an assumed known relative permeability.

## Formula and one extra normal readout

At positive real s and mode k>0 define m=√(k²+C) with C=sS/κ and use Z_d,Z_u as in the earlier notes. Let B=Z_u−Z_d>0. The positive outward flux j_out=κ p′(0) is set to H p(0), where H≥0 is a **known physical pressure-to-flux conductance**, and outside reservoir pressure is zero. Thus p′(0)=ℓp(0), ℓ=H/κ. Writing p=p_h exp(−kz)+p_q exp(−mz), this gives p_q/p_h=−(k+ℓ)/(m+ℓ). The boundary stress formula previously derived yields

    Z_H(k)=−σ_zz/(k w)=Z_u−B·[2k/(m+k)]·(k+ℓ)/(m+ℓ).

It reproduces sealed and drained limits at H=0 and H→∞. At finite H the dependence on κ is separate from C: `(k+ℓ)/(m+ℓ)` is strictly increasing in ℓ since m>k. Therefore, after three drained modes determine Z_d,Z_u,C, **one** additional normal readout at known H>0 and any one k>0 determines κ. Compute d=(Z_u−Z_H)/(B·2k/(m+k)), then κ=H(1−d)/(dm−k). The interval k/m<d<1 is a consistency check.

Now S=κ C/s. If α>0 is known, let u=G/M. Because B=2u²α²/S, u=√(BS/(2α²)); then G=Z_d/[2(1−u)], M=G/u, K=M−4G/3 and c=S−α²/M. Compatible positive normal data thus recover **all four G,K,c,κ** with no transverse or flux readout. If α is not known, this does not uniquely recover all five parameters: u=√(BS/(2α²)) can still vary with α for an interior compatible truth. A calibrated transverse displacement ratio (as in the preceding note) or independent α resolves that last freedom.

## No perfectly drained or sealed settings required

At fixed s,k write Z_H(k)=D_k+E_k/(H+ν_k), where D_k=Z_(∞)(k), ν_k=κm>0, and E_k=B·[2k/(m+k)] κ(m−k)>0. Any three distinct finite settings H_0<H_1<H_2 (all may be strictly positive) give

    R_H=[(Z_0−Z_1)/(Z_1−Z_2)] (H_2−H_1)/(H_1−H_0)
       =(H_2+ν_k)/(H_0+ν_k)>1,
    ν_k=(H_2−R_H H_0)/(R_H−1).

The differences then determine E_k and D_k. At a second distinct k, three more normal readouts give a second ν. For k_2>k_1, κ²=(ν_{k_2}²−ν_{k_1}²)/(k_2²−k_1²) and C=(ν_{k_1}/κ)²−k_1². This recovers B from E_k and Z_u from D_k. With α known this is a purely normal reconstruction using only finite Robin settings. Alternatively at one k and two s, ν(s)^2=κ² k²+κ S s, yielding the same constants if G,K,c,κ,α do not depend on s. No minimal-readout claim is made for these procedures.

If the experimentally controlled knob is only ℓ=H/κ rather than known H, there is no new material scalar. If changing the membrane changes normal stiffness, α, slip, or local material coefficients, those departures are outside the theory. Very small H/κ and very large H/κ approach the previously ambiguous endpoints, so in practice a slope/calibration regime near m is required; no precision or lab feasibility is asserted. For the exact previous alias with α=1 at s=3,k=1 and H=1 we obtain distinct rational normal impedances, despite exact fully drained and sealed matching.

Run `python3 check.py | cmp - replay.txt` for the synthetic mode benchmark, including three strictly positive conductance settings at each mode. The normal-only result is an analytic supplement, not a material fit.
