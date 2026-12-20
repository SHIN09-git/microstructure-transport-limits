# Terminal detection of the diffusion-weighted depth of a swelling core

Author self-check; no experiment, independent review or priority claim. Use the [radial mechanical rank-one impedance law](../chemoelastic-active-layer-terminal-signature/README.md). One homogeneous swelling core, radius r₀, has nonzero constant loading weight f_c. Outside, finitely many concentric shells indexed j=1…n are chemically mobile but non-swelling, so their weights are zero. Each layer has constant mobility m_j and local Hessian L_j, D_j=m_j L_j, e_j=m_j/√D_j; core index 0. Fixed positive elastic clamp parameter τ, permeable interfaces, unchanged electrical contact. This is an exact real-Laplace statement, not a noise-robust experimental inversion.

Let T=Σ_j (r_j−r_{j−1})/√D_j, P=2^−n∏_{j=1}^{n−1}(1+e_{j+1}/e_j), and J=(r₀/R) f_c e₀/[(e₀+e₁)P]. Then

    lim_{p→∞} p exp(2√p T) [Z_τ(p)−Z_0(p)] = τ J² > 0 .

An exact terminal difference yields T from its logarithmic slope, and one shell of independently known D then yields its thickness. Unknown multilayers are not individually recovered from this slope; direct high-frequency measurement would require resolving an exponentially weak difference.

## Proof

Use y=pL_0(p)^−1 H^−1 f from the previous note. Its L² limit is f. In the core its radial equation is y−a_p minus m₀ L₀/p times its Laplacian equal to zero, where a_p is constant: H on the core is local multiplication plus a rank-one core-mean term. Here a_p→f_c by strong convergence of means. In the non-swelling shells elasticity contributes no term to μ, and y solves the corresponding homogeneous equation with a_p=0. At the exterior y'(R)=0. The core derivative at r₀ is (y(r₀)−a_p)d₀, where d₀=k₀ coth(k₀r₀)−1/r₀, k_j=√(p/D_j); m₀d₀/√p→e₀.

In shell j let z=r y, and use state U=(z,−m_j(z'−z/r)/√p), continuous across each interface. Auxiliary state (z,−m_j z'/√p) propagates inward by the matrix with rows (cosh(k_jℓ_j),sinh(k_jℓ_j)/e_j) and (e_j sinh(k_jℓ_j),cosh(k_jℓ_j)), from z''=k_j²z. The conversion to U is a lower triangular O(p^−1/2) perturbation of identity since r≥r₀>0. After scaling by exp(−k_jℓ_j), the U transfer tends to ½(1,e_j)^T(1,1/e_j). Multiplication of these finite matrices in radial index order, acting inward on (R y(R),0), gives rescaled first column P(1,e₁)^T. Thus the interface flux matching is −m₀(y(r₀)−a_p)d₀/√p = (e₁+o(1))y(r₀); it implies y(r₀)/a_p→e₀/(e₀+e₁). The positive first-column factor gives exp(√pT)y(R)→J. In the rank-one terminal identity its squared trace is multiplied by γ/[1−γ⟨H^−1 f,y⟩], which tends to τ because y→f. The stated limit follows.

Run python3 check.py and compare stdout against replay.txt. The replay implements the exact (numerically scaled) shell transfer and core mean correction for one synthetic example. Its ordinary floating point is illustrative, not used as an interval bound.
