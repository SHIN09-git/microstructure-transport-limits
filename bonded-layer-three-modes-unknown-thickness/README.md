# Three exact normal modes recover an unknown bonded-layer thickness

Author self-check. The earlier [two-mode result](../bonded-layer-two-normal-modes/README.md) assumed d known. Here one only knows an independent lower bound d_min>0. In the same rigid-bonded, homogeneous isotropic, shear-free, quasistatic viscoelastic layer with no pore-fluid coupling, **three prescribed finite mode lengths k, 2k, 3k globally identify d,G,K at a positive real Laplace evaluation** if k d_min≥8. This is a sufficient exact protocol with extremely poor conditioning in raw measurements for thick samples, not a practical mode recommendation, a minimality claim, or a finite-precision material fit. The established forward kernel is [Essink et al., Eq. (2.5)](https://doi.org/10.1017/jfm.2021.96).

Use θ=3−4ν∈(1,7), l=2kd≥16, and W=(1−ν)/G>0. The normalized mode amplitudes are Y_j=jk J_(jk)=W[1−e(jl,θ)] using defect

    e(L,θ) = [(P_L/θ) exp(−L)+2 exp(−2L)]/[1+(Q_L/θ) exp(−L)+exp(−2L)],
    P_L=(L+1)^2+θ², Q_L=L²+θ²+1.

Experimentally ideal ratios R=(Y_3−Y_2)/(Y_2−Y_1)>0 and A=(Y_2−Y_1)/Y_3>0 remove W. Let λ_j=log e(jl,θ), and r_12=exp(λ_2−λ_1), r_23=exp(λ_3−λ_2). Then

    log R=λ_2−λ_1+log(1−r_23)−log(1−r_12),
    log A=λ_1+log(1−r_12)−log(1−exp(λ_3)).

The proof below gives uniform derivative estimates on l≥16, 1≤θ≤7:

    ∂_l log R<−0.96,  |∂_θ log R|<0.043,
    |∂_l log A|<1.04,  ∂_θ log A<−0.10.

To see global injectivity, for any two parameters with equal R, first vary l while holding one θ fixed and then vary θ; integration on horizontal and vertical segments gives |Δl|≤(0.043/0.96)|Δθ|. The strictly θ-decreasing log A at fixed l cannot then be counteracted by its magnitude ≤1.04 sensitivity to l. More generally

    (0.10−1.04·0.043/0.96)|Δθ|
        ≤ |Δ log A|+(1.04/0.96)|Δ log R|,
    0.96|Δl| ≤ |Δ log R|+0.043|Δθ|.

After recovering θ,l, take W=Y_3/[1−e(3l,θ)] and d=l/(2k), ν=(3−θ)/4, G=(1−ν)/W and K=2G(1+ν)/(3(1−2ν)). With exact time traces the same d is used at every evaluation. No uniqueness is asserted if thickness changes with frequency or the bonding model fails.

## Uniform estimates

Write x=exp(−L) and log e=−L+2 log L−log θ+φ with

    φ=log(P_L/L²)+log(1+2θx/P_L)−log(1+Q_L x/θ+x²).

At L≥16, the derivative of the first term in θ is 2θ/P_L in [0,7/169], and its L derivative is −2(L+1+θ²)/(L P_L), between −132/4096 and 0. The remaining two log derivatives differ from zero in θ by ≤(L²+3)x and in L by ≤(L²+2L+53)x, so they are respectively <1/20000 and <1/10000 for L≥16. These upper bounds follow by differentiating the two nonnegative log arguments (apart from the leading 1), using P_L≥L² and θ∈[1,7]; the polynomial times exp(−L) decreases for L≥16. The rational checker bounds exp(−16) above using e>8/3.

Also `L² exp(−L)/(2θ) ≤ e(L,θ) ≤ 2L² exp(−L)/θ`, directly from the defect formula and L≥16. Thus both successive defect ratios are ≤16 exp(−l)<1/300000, as is e(3l,θ). On logarithmic correction terms |∂ log(1−z)|≤z/(1−z)·|∂ log z|. For z=r_12,r_23 or e(3l,θ), crude |∂_l log z|≤8 and |∂_θ log z|≤4 follow directly from the λ formulas and previous bounds. The two corrections in each expression therefore contribute <16/299999 and <8/299999 respectively. For λ_2−λ_1, the leading θ terms cancel, and the monotone positive base quantities 2θ/P_(2l)≤2θ/P_l imply its residual absolute θ derivative ≤7/169+2/20000. Its l derivative is ≤−1+132/4096+3/10000: use φ_L(2l)≤1/10000 and φ_L(l)≥−132/4096−1/10000. For λ_1 separately, the θ derivative ≤−1/7+7/169+1/20000, and the absolute l derivative is at most 1+132/4096+1/10000. Combining these yields the four inequalities above, with strict rational slack verified by `python3 check.py | cmp - replay.txt`.

**Raw-data limitation.** As d→∞ at fixed k, all Y_j→W for any θ, and the ratio inputs use differences between nearly identical amplitudes. Thus no uniformly stable inversion from absolute-noise mode measurements exists on this unbounded thickness class even for θ (take different θ and same W). Inversion of log differences is not a claim of good conditioning in raw force data. The higher-k sufficiency range is deliberately conservative; lowering it, changing the mode design, and independent finite-size benchmarks remain open in this note.
