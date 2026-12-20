# Four normal modes recover bonded-layer thickness in the exact three-mode alias range

Author self-check for the homogeneous isotropic, rigid-bonded, shear-free and quasistatic layer, using the [classical kernel](https://doi.org/10.1017/jfm.2021.96). This is a globally injective exact protocol, not an instrument specification or a claim of optimal mode count for all designs. One needs only a known lower thickness d_min with k d_min≥2, and measures k,2k,3k,4k at a positive real Laplace evaluation. The resulting dimensionless range l=2kd≥4 includes the [exact auxetic three-mode aliases](../bonded-layer-three-mode-exact-counterexample/README.md) and improves the sufficient l≥16 range of the [earlier three-mode proof](../bonded-layer-three-modes-unknown-thickness/README.md).

Write θ=3−4ν∈(1,7), W=(1−ν)/G, and Y_j=jk J_(jk)=W (1−e_j) with e_j=e(jl,θ) as defined in the preceding notes. Form the two adjacent-ratio observables

    R_1=(Y_3−Y_2)/(Y_2−Y_1),    R_2=(Y_4−Y_3)/(Y_3−Y_2).

Denote partial derivatives of log R_i by (a_i,b_i) in coordinates (θ,l). We show b_1<0, a_1<0, and **a_2−b_2 a_1/b_1>0** for all l≥4 and 1≤θ≤7. At each fixed θ, R_1 falls strictly from its positive value at l=4 to zero as l→∞. Since R_1(θ,4) decreases in θ, the θ values where a prescribed positive R_1 is possible form an interval. On the interior of this interval its unique thickness contour l(θ) is differentiable and log R_2 increases strictly along it, including continuously up to admissible endpoints. Thus the two ratios fix θ,l; any one Y fixes W; known k converts l to d. The bulk and shear recovery formulas in the earlier note then apply. A fourth exact modal value necessarily separates any of the witnessed three-mode aliases if all four readings share this model.

## Verification of the sign

Let λ_j=log e_j and r_j=exp(λ_(j+1)−λ_j)=e_(j+1)/e_j. For i=1,2,

    log R_i=λ_(i+1)−λ_i+log(1−r_(i+1))−log(1−r_i).

On the compact rectangle (θ,l)∈[1,7]×[4,16] use the exact log-defect derivatives of the preceding alias checker with interval arithmetic. The code removes the common −1/θ and 2/l terms before differencing derivatives. It verifies the two strict negative signs and the positive level slope in every dyadic subbox; it is not a sampled-point sign check.

For l≥16 use the large-mode formulas from the earlier three-mode proof. Put P_j=(jl+1)^2+θ² and g_j=2θ/P_j. For L≥16 the derivative perturbation beyond g=2θ/P_L is ≤(L²+3) exp(−L)<1/(90 L²): L²(L²+3) exp(−L) decreases and its endpoint is bounded by e>8/3. Also r_j<1/300000 for j=1,2,3 using the earlier two-sided defect envelope. Each θ derivative of log r_j is bounded by 3θ/l² (the common −1/θ term cancels), so the two logarithmic corrections contribute at most 6θ/(299999 l²).

For the principal differences, g_1−g_2≥θ/l², using P_1≤(4/3)l², P_2≤(9/8)(2l)², and P_2−P_1=3l²+2l. Also 0<g_2−g_3≤(41/144)θ/l² by P_2P_3≥36l⁴ and P_3−P_2=5l²+2l. Including the derivative errors proves −a_1>0.98 θ/l² and |a_2|<0.30 θ/l². The l-derivatives have a main term −1 and deviations <0.09: each j∂_Lφ(jl,θ) has absolute value <0.04 for j≤4, and the log-corrections contribute <4/299999. Hence −1.09<b_i<−0.91. It follows that

    a_2−b_2 a_1/b_1 > [−0.30+(0.91/1.09)·0.98] θ/l² > θ/(2l²).

Exact rational inequalities and the interval coverage replay with `python3 check.py | cmp - replay.txt`. As d increases without an upper bound, raw differences Y_(j+1)−Y_j remain exponentially small; injectivity does not give uniform absolute-noise stability. Additional positive proof for a different lower-thickness design and bench calibration are left open.
