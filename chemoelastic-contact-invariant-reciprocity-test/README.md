# A reciprocal two-port consistency test for changing the mechanical fixture

Author-side checked linear theory and an arithmetic test case, no independent review, experiment or priority claim. Control-port reciprocity and passive termination are standard; the aim here is a falsification protocol for distinguishing an unchanged mechano-electrochemical sample under a new fixture from changed contacts or state. Related primary work includes [multiphysical impedance spectroscopy of porous electrodes, 2026](https://doi.org/10.1149/1945-7111/aeab12), which derives current-to-stack-stress transfer in a porous model, and [Efaw et al., pouch-cell constant-gap and constant-pressure fixtures](https://doi.org/10.1016/j.device.2024.100660), which compares battery performance under different fixture designs. Neither is used here as matched spectral validation; the latter's article states detailed data are available on request, and no acquisition or outreach was done.

## Exact reciprocal feedback law

Use small perturbations at the same equilibrium and common conventions: I is inward molar flux in the chosen normalization, V the conjugate chemical/electrical output after fixed unit conversion, u a measured generalized extension, and F the tensile generalized mechanical force (work F u). If electrical feeds include additional Faradaic partition or changed contact, the test need not hold. Assume quasistatic mechanical elimination of other coordinates, convex reciprocal quadratic free energy, and linear dissipative concentration dynamics with self-adjoint nonnegative mobility M. A single mechanical displacement coordinate can be written in the energy as

    E(c,u)=½⟨c,H c⟩ + [u−⟨f,c⟩]²/(2 C_m),

where H is free-support chemical Hessian and C_m>0 the purely mechanical compliance. This completion of squares defines f with no assumed spherical shape. With applied force, u=⟨f,c⟩+C_m F and μ=Hc−Ff. Let b denote the boundary flux/effort functional conjugate to I, w=H^−1f, L_p=pH^−1+M, h=b(L_p^−1 w), and S=C_m+⟨f,w⟩−p⟨w,L_p^−1w⟩. Zero-initial weak dynamics gives μ=L_p^−1(b I−p w F). Thus

    V=Z_0 I−p h F,    u=h I+S F.

For complex p use the analytic symmetric bilinear pairing, not complex conjugation. For real p>0, S≥C_m by L_p≥pH^−1. More generally S=C_m+⟨g,A(p+A)^−1 g⟩ with real g=H^−1/2 f and nonnegative self-adjoint A=H^1/2 M H^1/2 defined via the mobility form; its real part is at least C_m for Re p>0. If a linear external spring imposes F=−s u, s≥0, then

    Z_s−Z_0 = p s h²/(1+sS),    G_s:=(−F)/I = s h/(1+sS).

The reciprocal prediction h=u/I under force control F=0 is equivalent to h=−(V/F)/p under electrically open perturbation I=0. S is u/F in the latter experiment; I=0 is not prescribed V. With these independently measured open-transfer quantities, the electrical change under a different calibrated fixture can be predicted without fitting particle shape, diffusivity or phase geometry. Alternatively, two nonzero compression-force spectra G_s under known distinct springs recover h,S from the intercept and slope of s/G_s=(1+sS)/h where h≠0, then predict Z_s−Z_0=p h G_s. A complex squared h (phase doubles), not |h|², enters the electrical prediction. The same algebra works for finite vector force/displacement ports with h column and symmetric S, giving p hᵀ K(I+SK)^−1h for a passive stiffness matrix K.

## What to test

Use the same cell and electrochemical state, same mean force, temperature, contacts/current path and small-signal amplitudes, deliberately changing *tangent stiffness* rather than static preload. Calibrate force/displacement signs, fixture stiffness and dynamical delay. An offset in static force at unchanged tangent coefficients merely shifts the affine equilibrium and does not change this linear transfer; real pressure changes can alter contact, reaction and transport and are not equivalent to adding a tangent spring. Independently record open mechanical compliance and the free swelling transfer, then compare the predicted and observed complex spectral difference under a chosen added known spring. Testing both cross directions supplies an internal reciprocity/sign check. Disagreement can falsify the unchanged reciprocal linear-sample assumptions, but cannot by itself attribute the error to contact, nonlinearity, changed chemistry or an unmodeled mechanical port. Agreement is not a unique microstructural inference. No new hardware or experiment was performed.

Run python3 check.py and compare with replay.txt; the rational and complex one-mode example checks the closure and phase convention.
