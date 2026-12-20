# A fluctuation–dissipation certificate that does not confuse quenched covariance with non-Onsager dynamics

Author-checked research draft; no independent review or experiment.

[Cook's spinodal noise formulation](https://www.sciencedirect.com/science/article/pii/0001616070901446) motivates the thermal-innovation channel. [Passive covariance reconstruction](https://github.com/SHIN09-git/microstructure-transport-limits/tree/8bed78599ec3b6f5d5599d7ccfbfa59dcaf08b63/spinodal-passive-matrix-ordering) separates this channel from detector noise. Here it gives a local matrix test for a fluctuation–dissipation-consistent linear phase-field model, and supplies the observed mobility metric even when deterministic pencil matrices commute. The test does not infer a microscopic equilibrium state from mere time-correlation symmetry.

## Mobility readout and optical invariants

At a fixed homogeneous composition and known thermal scale Θ>0, assume the linear multicomponent Cook model at p=|q|²>0:
```
L_p=−p M (H+pK),       Q_p=2 Θ p M ,
```
with M,K symmetric positive definite and H symmetric, and Q the infinitesimal process-innovation covariance. Independent measurement noise is not included in Q. The model may be in a quenched transient with arbitrary initial covariance; coefficients are constant over the fitted local window, or instantaneous limits are used. Thermal units absorb any known normalization from Fourier convention.

With unknown static common species mixing G and unknown scalar transfer g_q≠0 for each visible mode, the imaged generator is L_p^Y=G L_p G⁻¹ and imaged process covariance Q_p^Y=|g_q|² G Q_p G*. For real species mixing use transpose, or conjugate transpose in complex Fourier notation. In particular
```
L_p Q_p = Q_p L_pᵀ
```
is equivalent to the same symmetry of L_p^Y Q_p^Y under this congruence. It is a distribution-independent local generator/noise test under the white-innovation assumptions. It does not require the signal covariance Σ_p to be its equilibrium value. For example L=diag(−1,−2), Q=2I obey this symmetry, but with initial Σ=[[2,1/2],[1/2,1]] the cross-covariance derivative LΣ is not symmetric. Thus asymmetry of ordinary time correlations in a quench alone is not a test for loss of Onsager reciprocity. Conversely symmetry of one L,Q pair does not by itself give a stable gradient tensor, common mobility across modes, or a globally integrable free-energy Hessian.

## Recover instantaneous Q from a constant finite observation window

With time-constant L and Q on an interval of duration T, covariance analysis supplies F=exp(TL), imaged process increment covariance R_T, and imaged signal covariance separately from detector noise. If L is diagonalizable with real eigenvalues in the assumed physical class (or has been recovered with a valid exact branch), the map
```
R_T = ∫₀ᵀ exp(uL) Q exp(uLᵀ) du
```
is invertible on symmetric matrices. In any real eigenbasis, transform by congruence. Each ij entry multiplies by the positive scalar ∫₀ᵀ exp(u(λ_i+λ_j))du, including the zero-sum limit T. This proves identifiability of Q without taking the derivative of a noisy same-time covariance, conditional on a fixed generator in that window. Detection errors can be removed by the [bracketed finite-frame certificate](https://github.com/SHIN09-git/microstructure-transport-limits/tree/c22e53b5deb7ad0c9c514c4c2fe3ec292599ee09/spinodal-covariance-certificate); very short or badly conditioned windows can still amplify noise. A time-varying generator or unknown detector correlations is a different inversion.

## A local multi-mode existence test, and recovery despite commuting drift

At a fixed composition, observed matrices compatible with this model must satisfy:

1. At two or more positive mode squares all generators fit L_p^Y=−p(B_Y+pA_Y) in one common species frame.
2. Q_p^Y/(2Θp) are positive definite and positive scalar multiples of one common matrix, with multiplicative ratios constant across composition if blur is static.
3. For M_* equal to the reference measured Q_(p0)^Y/(2Θp0), the matrices K_*=M_*⁻¹ A_Y and H_*=M_*⁻¹ B_Y are symmetric and K_* is SPD.

At a single composition these conditions are also sufficient in imaged coordinates: take the reference gain magnitude as one, choose the positive other gain factors from the proportionality, use M_*,K_*,H_* directly, and choose a local quadratic free energy with Hessian H_*. Over an interval or higher-dimensional composition family, H_* must also be an integrable Hessian in the **calibrated common composition coordinates**, a separate thermodynamic check. Absolute species mixing and common force/contrast scale remain unobserved unless calibrated; one known reference transfer and known constituent units fix that scale. Without an absolute gain, relative mobility across concentrations and the shape of the Hessian still follow in the chosen consistent units because the remaining factor |g_(p0)|² is global. The drift pencil need not be irreducible or noncommuting here: measured process covariance supplies the metric directly, removing the simultaneous-symmetrizer degeneracy only because the thermal noise law is an extra verified modeling assumption.

Run `python3 check.py | cmp - replay.txt` with SymPy for the finite-window Q inversion algebra and an explicit nonstationary-covariance mismatch under an otherwise reciprocal process. No actual experimental noise law, stationarity, or journal tier is established by this note.
