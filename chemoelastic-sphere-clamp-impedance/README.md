# A radial mechanical clamp changes the chemical capacity, not the diffusive spectrum

Analytic note, author self-check. [Li, Zhang and Yang (2022)](https://doi.org/10.1016/j.electacta.2022.140732) numerically study stress-assisted PITT in spheres, and [the 2026 multiscale mechanics preprint](https://arxiv.org/abs/2608.20163) includes elastic constraint in a reduced electrode model. The present calculation is an exact **linear small-signal, homogeneous, radial** model with a calibrated mechanical spring. It gives a clamp-difference spectral test and explicit identifiable parameter combinations; it does not replace heterogeneous electrode mechanics or fit the cited results.

## Elasticity reduction

Use reference sphere radius R, bulk modulus K>0, shear modulus G>0, and isotropic eigenstrain β c I in linear elasticity, c the concentration perturbation. The radial displacement is u(r) and traction uses tensile stress positive. Model a passive radial support by
     
     σ_rr(R)=−S u(R)/R,            0≤S≤∞,
     
where S has units of stress. S=0 is free, S=∞ is fixed radial displacement. Define (H=K+4G/3) and (A=3Kβ/H). Radial Navier equilibrium implies ((div u)'=A c'), hence
     
     div u=A c+B,              u(R)/R=(A c_bar+B)/3,
     σ_rr(R)=K B−(4G/3)A c_bar,
     B=A(4G−S)/(3K+S) c_bar .
     
These follow by integrating the radial divergence from the regular center and enforcing the spring equation. Hydrostatic stress is (K[(A−3β)c+B]). With linear stress-free chemical slope χ>0 and chemical potential (mu=χ c−β,tr σ), this yields
     
     μ=L c+M_S c_bar,
     L=χ+12 K G β²/H,
     χ_S=L+M_S=χ+9Kβ² S/(3K+S).
     
The uniform part of μ depends on the support but the local slope L does not. With constant mobility (mathcal M>0), bulk concentration therefore diffuses with (D=mathcal M L), independent of S when the other model parameters are fixed. This does **not** say that D equals an unstressed chemical diffusivity: the factor L contains the local stress contribution. The same phenomenon can be seen from the general homogeneous Navier equation, (Delta[H div u−3Kβc]=0); only for the regular radial case is that harmonic correction spatially constant.

## Exact impedance and the clamp test

Let j denote inward intercalation flux per area and let an ideal linear interfacial contact add resistance (R_{ct}) from surface chemical potential to the imposed chemical potential. No double-layer charging, parasitic current, phase change, elastic inertia, evolving particle radius, contact variation, or heterogeneity is included. In Laplace variable p at zero initial perturbation, (par c=3j/R). For radial diffusion the surface flux transfer uses (z=sqrt{p/D}):
     
     c_surface/j = 1/[D(z coth(zR)−1/R)].
     
Thus the chemical impedance per area is
     
     Z_S(p)= R_ct + L/[D(z coth(zR)−1/R)] + 3 M_S/(R p).
     
At two clamps on the same particle, with contact and material properties unchanged, the difference is **exactly** (3(χ_{S2}−χ_{S1})/(Rp)), at every positive real p and by continuation at nonzero physical frequencies. After their equilibrium capacity terms are removed, the complete diffusive responses coincide. In GITT-like current control this is a pure accumulated-charge offset (during rest it remains a constant for that pulse). In PITT the admittance is 1/Z, so the **current curves do change**; the difference identity is for impedance, not a claim of unchanged potentiostatic traces. Significant remaining clamp-dependent frequency structure would falsify at least one of the assumptions, without identifying which.

## What can be identified in the ideal inverse model

When R is independently known, exact Z at one support determines R_ct, L, D and χ_S. For positive p let
     
     h₀=lim_(p→∞) sqrt(p)(Z_S−R_ct) = L/sqrt(D),
     h₁=lim_(p→∞) p[Z_S−R_ct−h₀/sqrt(p)] = (3χ_S−2L)/R,
     lim_(p↓0) p Z_S = 3χ_S/R.
     
Consequently (L=(3χ_S−R h₁)/2) and (D=(L/h₀)^2), then (mathcal M=D/L). These are limiting exact coefficients, not finite-range measurement accuracy guarantees. Without R a radius scale alias can remain.

With a genuine free experiment χ=χ₀. Write (Delta=L−χ) and (B=9Kβ²), so
     
     χ_S−χ=B S/(3K+S),       Δ/B=(4G/3)/(K+4G/3).
     
If swelling is nonzero and two distinct positive finite clamping stiffnesses S_i are independently known, the line (S_i/(χ_{S_i}−χ)=(3K+S_i)/B) determines B and K. The second identity determines G, then β²=B/(9K); the sign of β is not visible without a mechanical displacement observation. An ideal fixed displacement and one distinct nonzero finite clamp also suffice since the former gives B directly. If β=0 none of the elastic coefficients is detectable from this electrical comparison.

A single nonzero finite clamp plus the free experiment does **not** identify K,G,|β|, even with entire exact spectra. Keep χ, Δ, D and the observed positive shift d=χ_S−χ fixed. For any K>0 with (B=d(3K+S)/S>Delta), choose (G=(3K/4)Delta/(B−Delta)) and β²=B/(9K). This continuum of distinct elastic choices reproduces both electrical responses exactly. The synthetic replay gives two explicit instances.

Run `python3 check.py | cmp - replay.txt` for the elastic reductions, inverse formulas and an exact paired alias. No real support stiffness, battery measurement or practical identifiability claim is made.
