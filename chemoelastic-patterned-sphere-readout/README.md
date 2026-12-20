# Patterned spherical readouts separate elasticity with only one nonzero clamp

Analytic note, author self-check, extending the [radial clamp impedance](../chemoelastic-sphere-clamp-impedance/README.md). It assumes an ideal spatially addressable electrode on a homogeneous isotropic sphere, small linear Vegard strain, quasi-static mechanics and a radial surface spring with zero tangential traction. The bulk mobility and electrical contact are unchanged between modes and clamps. A homogeneous terminal current does not measure the patterned modes below, and no physical apparatus or data is claimed.

## Harmonic thermodynamic correction

Use K,G,β,χ,R,L,D and S as in the radial note, and let (lambda_e=K−2G/3) be the elastic Lamé coefficient. Fix one real spherical harmonic Y of degree ℓ≥2 with (int_{S²}Y²=1), and let (h=(r/R)^ell Y). (The degree-one traction resultant requires separate mechanical treatment and is not used.) Restrict the concentration to (c_ell(r)Y) and put (m=R^{-2}int_{B_R} c h,dx). For this mode, elasticity reduces the chemical potential to
     
     μ=L c+γ_(ℓ,S) m h .
     
Indeed (operatorname{div}u−(3Kβ/(K+4G/3))c) is harmonic by the divergence of Navier equilibrium, and its regular ℓ component is a multiple of h. The reduced chemical Hessian is self-adjoint because the elastic part is a minimized quadratic energy. Its difference from the common local multiplier L has range in the span of h in this mode; self-adjointness therefore makes it a constant times h tensor h, giving the stated moment form. No truncated radial expansion is needed.

Put (B_ell=2ell²+4ell+3),
(Q_ell=K B_ell+(2G/3)ell(ell−1)>0), and (J_ell=(2ell+3)(ell+1)/Q_ell). The exact free and clamped coefficients are
     
     γ_(ℓ,0) = −18 K²β²G (ℓ+1)(ℓ+2)(2ℓ+3) /
                         [R (K+4G/3) Q_ℓ],
     γ_(ℓ,S)−γ_(ℓ,0) = (3Kβ J_ℓ)² S/[R(1+S C_ℓ)],
     
where the normal elastic compliance is
     
     C_ℓ = [ℓ(2ℓ+1) λ_e + (4ℓ²−2)G] / [2(ℓ−1)G Q_ℓ] .
     
These are stress-normalized: a unit normal traction Y on the sphere, with free tangential traction, has divergence J_ℓ h and radial displacement (R C_ell Y) at its surface. C_ℓ has the positive sign of elastic compliance.

### Derivation of elastic constants

In the unit ball coordinate write displacement divided by R as (d_0 ∇h+d_1 x h+d_2 |x|²∇h), with homogeneous harmonic polynomial h of degree ℓ. Its divergence coefficient is (d=(ell+3)d_1+2ell d_2). The surface tangential traction factor is (G[2(ell−1)d_0+d_1+2ell d_2]), hence determines (d_0). The normal stress after that elimination is (-Gd_1+(lambda_e+G)d), minus (3KβY) for an eigenstrain test c=h. The homogeneous Navier coefficient is (G[2d_1+(4ell+2)d_2]+(lambda_e+G)d). Setting it zero and the surface normal stress to one gives d=J_ℓ and (u_r/R=[(2ell+1)d_1−d]/[2(ell−1)]), yielding C_ℓ. For test c=h the Navier right side is (3Kβ∇h) and the total normal stress is zero; solve the same two equations with both right-hand sides (3Kβ). This gives (d=3Kβ B_ell/Q_ell) and hence γ_(ℓ,0), since (m=R/(2ell+3)) for that test and the stress correction is −3Kβ times the difference between d and (3Kβ/(K+4G/3)).

For general radial profile in this harmonic, reciprocity with the unit mechanical traction test gives the traction-free normal displacement amplitude divided by R as (3Kβ J_ell m/R): the virtual work pairs (3Kβ c) with the traction test's divergence, and (int_{S²}Y²=1). Adding the spring scales that free boundary amplitude by (1/(1+S C_ell)), via superposition of the homogeneous normal-traction solution. Its divergence change multiplied by −3Kβ gives the second formula.

## Patterned electrochemical impedance

Let (z=sqrt{p/D}) at positive-real Laplace variable p, and (i_ell) be the regular modified spherical Bessel function. Define
     
     T_ℓ(p)= i_(ℓ+1)(zR)/[z i_ℓ(zR)] .
     
Since h is harmonic, interior concentration obeys the same diffusion equation as the radial mode. The regular mode profile is proportional to (i_ell(zr)). Its moment-to-surface ratio is T_ℓ by the radial Bessel integral. Also (D(partial_r c_ell(R)−ell c_ell(R)/R)=p T_ell c_ell(R)) by the Bessel derivative identity. The inward flux amplitude is (mathcal M ∂_r μ_ell(R)); including the unchanged local contact resistance, the patterned chemical impedance obeys
     
     [Z_ℓ(p)−R_ct]^−1 = mathcal M ell/R + p T_ℓ(p)/[L+γ_(ℓ,S)T_ℓ(p)] .
     
The first term represents steady redistribution among positive and negative portions of the mode, whose net surface current is zero. In particular the zero-frequency limit after subtracting contact is (R/(mathcal Mell)), independent of clamp, unlike the radial 1/p capacity pole. Still the following transformed quantity has an exact constant clamp shift:
     
     p/{[Z_ℓ−R_ct]^−1−mathcal Mell/R} = L/T_ℓ(p)+γ_(ℓ,S).
     
The expression is well-defined at positive p: (0<T_ell≤R/(2ell+3)) by comparison of the modified Bessel radial profile with (r^ell); the worst negative free γ still leaves (L+γ T_ell>0) by positivity of the reduced chemical Hessian on c=h. Positive clamping only increases γ. No assertion is made about experimental stability of the subtraction near zero.

## Inverse consequence

The free radial mode with known R provides χ, L and D as in the preceding note. When (Delta=L−χ>0), an absolute free **quadrupole** response yields γ_(2,0) from the last formula. In particular
     
     −R γ_(2,0)/Δ = 126/[19+(4/3)(G/K)],
     
strictly decreasing in G/K. This determines G/K. Then (B=9Kβ²) follows from (Δ/B=(4G/3)/(K+4G/3)). One known positive finite clamp on the **radial** experiment supplies (d=χ_S−χ=B S/(3K+S)), yielding K, then G and β². Thus the exact alias for free plus one clamped *radial* experiment is broken by one absolute patterned free mode, not by declaring ordinary impedance to contain spatial measurements. The sign of β is still absent. If β=0 the division by Δ is unavailable, precisely because this coupling carries no elasticity information.

Run `python3 check.py | cmp - replay.txt` for exact rational traction, compatibility and inverse identities at several degrees and selected elastic constants. No actual patterned electrodes, fitted spectra, or spatially heterogeneous battery predictions enter the check.
