# A whole normal indentation compliance map loses one graded Lamé profile

Research draft, author self-checked; no independent review or measured data. Motivated by [Lee, Barber and Thouless, Indentation of an elastic half space with material properties varying with depth](https://pmc.ncbi.nlm.nih.gov/articles/PMC2808696/), which concludes that indentation data can fit a chosen grading form but are relatively insensitive to distinguishing different grading models, and by [Zhang et al.'s finite-parameter thin-film indentation inverse](https://pubs-en.cstam.org.cn/article/id/ams_146939). This note concerns the **linearized elastic response of a depth-graded isotropic half-space**, not elastic–plastic indentation, a full nonlinear constitutive inverse, or actual load-contact curves. We overgrant the normal experiment every normal traction and its same normal surface displacement. This exact linear invisibility then applies to any data calculated solely from that full normal compliance to first order. No claim is made that distinct finite materials are exactly equivalent nonlinearly.

**Result.** At a known homogeneous isotropic background with Lamé constants λ,μ, μ>0 and 3λ+2μ>0, write β=μ/(λ+μ). For smooth perturbations δλ(z),δμ(z) supported in a compact subinterval of depth z>0, the full first variation in normal response is equivalent to the Laplace transform of the *one* invariant
     
     F(z)=β²(δλ(z)+δμ(z))+(1/2)(z²δμ(z))″.

Its nullspace contains all pairs δμ=g, δλ=−g−(z²g)″/(2β²), for arbitrary smooth compactly supported g, and consists exactly of these pairs. By measuring the **in-plane longitudinal displacement under the same normal traction**, with phase retained, one obtains a second Laplace transform and both Lamé contrasts are then uniquely determined. Alternatively a separate anti-plane shear traction/compliance does the same. These are exact uniqueness statements from ideal wavenumber curves on any open positive band, not a stable inversion or a proposal that phase-resolved tangential displacement is routinely acquired in spherical indentation.

## Fourier fields and sensitivities

Rotate the horizontal axes so the lateral mode is exp(i k x), k>0; write t=kz. Use plane strain in the x,z system. For unit normal outward traction and zero tangential traction the decaying displacement can be written u=exp(i k x)(i U,0,W) with
     
     U=B(t−β)e^(-t),    W=−B(1+β+t)e^(-t),    B=−1/(2μ k).

Its strains, after factoring out kB exp(i k x−t), have ε_xx=β−t, ε_zz=β+t, ε_xz=−it, and div u=2β. Verify directly by substitution in the homogeneous static Navier equations and the traction t=σ(−e_z). For the reciprocal virtual tangential load of phase i in the lateral x-direction, with zero normal traction, use
     
     U=B(t−1−β)e^(-t),   W=−B(β+t)e^(-t).

The corresponding strains in the same units are ε_xx=1+β−t, ε_zz=β−1+t, ε_xz=i(1−t), div u=2β. Both loads need not be physically applied: Betti reciprocity expresses the cross compliance as an observation of the lateral response to the normal load, with the tangential load used only as a virtual test. This explains the i phase convention.

Differentiation of the elastic weak energy equation at fixed applied traction gives minus the background strain pairing against δC. For the normal compliance `D_N` and phase-calibrated cross compliance `D_X` this gives
     
     D_N(k) = −μ^(−2) ∫ e^(−2kz)[β²(δλ+δμ)+2(kz)^2 δμ] dz,
     D_X(k) = −μ^(−2) ∫ e^(−2kz)[β²(δλ+δμ)+2((kz)^2−kz) δμ] dz.

Here the Hermitian strain contraction counts both xz and zx. Twice integrating by parts in the normal formula produces F with no boundary terms because of interior support. The difference D_X−D_N=(2k/μ²)∫ e^(−2kz) z δμ dz thus yields the shear profile, and then F recovers δλ. For the alternative anti-plane traction the decaying scalar displacement is exp(i k x−k z)/(μ k), giving D_SH=−2 μ^(−2)∫e^(−2kz)δμ dz. Laplace transforms of compact support are entire in 2k: equality on a band implies all moments equal, and polynomial density gives exact uniqueness. Neither the cross response nor normal response separately identifies both profiles. The β² factor explicitly shows the force/compressibility sensitivity degenerates as the homogeneous reference approaches incompressibility.

The nonzero nullspace is allowed inside a positive homogeneous background by small scaling. For fixed k the homogeneous variational operator is coercive; resolvent/Neumann expansion for small Lamé perturbations gives a quadratic remainder, so these null directions are O(contrast²) in normal data on any fixed compact positive k band rather than yielding exact nonlinear equality. Actual indenter contact geometry and displacement-dependent loads are not solved here.

Run python3 check.py | cmp - replay.txt for exact traction/strain and normal–cross contractions.