# An exact depth-calibration gauge in opposite-face layer-removal measurements

Author self-check. The earlier [two-sided inverse theorem](../graded-removal-two-sided-overlap/README.md) uses **physical thickness labels**. Here both matched specimens have the same unknown smooth monotone mapping from the nominal cut label to the actual physical cut depth, with only the external endpoints calibrated. Observations are the dimensional pure-moment rigidity and free-release curvature; no separate thickness or membrane stiffness is presumed. Even both exact complete traces then share a **one-parameter** ambiguity. One independently known, strictly interior depth removes this gauge. The result is a theorem of the ideal scalar beam, not an etch-rate model or a diagnosis of [real apparatus uncertainties](https://doi.org/10.1016/j.ijmecsci.2006.07.002).

Work on unit original thickness. Use the reference physical cut t as a nominal parameter. Let A_L(t)=∫_0^t E, A_R(t)=∫_t^1 E, totals A_0, B_0=∫_0^1 zE(z)dz, and lever moments

    U_L(t)=∫_0^t (t−z)E(z)dz,   U_R(t)=∫_t^1 (z−t)E(z)dz.

For positive a,b satisfying a(A_0−B_0)+b B_0=1, let

    y(t)=b A_0 t+(a−b)U_L(t),    S(t)=y′(t)=a A_L(t)+b A_R(t)>0,
    Ẽ(y(t))=E(t)/S(t)^3.

Thus y is a monotone physical depth transform fixing both endpoints. It is the identity for a=b=1/A_0 and genuinely different otherwise.

## Exact equivalence of two bending scans

The transformed axial stiffnesses and lever moments at the same nominal cut obey

    Ã_L=A_L/(b A_0 S),   Ã_R=A_R/(a A_0 S),
    Ũ_L=U_L/(b A_0),     Ũ_R=U_R/(a A_0).

For example d(A_L/S)/dt=E b A_0/S², and multiplication by dy/dt gives exactly the transformed integrated modulus; the right side follows with the opposite sign. Then dŨ_L/dy=Ã_L and dŨ_R/dy=−Ã_R prove the lever formulas by the endpoint conditions. The centered lever distances Ũ_i/Ã_i are S times the old ones. Consequently the known formulas D_L′=E(U_L/A_L)^2 and D_R′=−E(U_R/A_R)^2 give d[D̃_i(y(t))]/dt=D_i′(t). Since D_L vanishes at 0 and D_R at 1, the two *dimensional* rigidity traces agree exactly at every nominal cut. A positive-thickness stencil, arbitrary moment schedule specified by nominal depth, or rereading the same curve cannot distinguish these moduli.

An explicit positive example: E=1, a=3/2, b=1/2 gives y=(t+t²)/2, Ẽ(y(t))=(t+1/2)^(-3). Both bending traces remain the constant-modulus curves in the nominal variable. The actual depth at nominal 1/2 is 3/8, even though endpoints match.

## Exact compatible stress transformation

Let N(t)=∫_0^t σ be the original residual force prefix, with initial force and moment zero. Set

    Ñ(y(t))=N(t)/S(t),
    σ̃(y(t))=σ(t)/S(t)^2−N(t)S′(t)/S(t)^3.

Force balance is preserved at 1. Moment balance is preserved too: by integration by parts, ∫ y dÑ=−∫ (N/S)dy=−∫ N dt=0. For the left scan define q_L=N/A_L, so q̃_L=b A_0 q_L. Its bending equation is q_L′=−(D_L k_L)′/U_L for the free curvature k_L. The transformed derivatives and lever factors cancel the coordinate factor exactly, giving k̃_L(y(t))=k_L(t): equivalently (D̃_L k̃_L) derivative in nominal t is the same and both free-release curves start at zero on the full section. On the right, use the reversed depth coordinate and q_R=−N/A_R, giving q̃_R=a A_0 q_R and the same curvature equality. No constant physical residual stress is assumed. In the stress-free case the free axial strain is also zero in both systems; generally this theorem preserves free curvatures, not the free axial strain traces.

## Completeness and one interior measurement

For full, exact opposite traces with an increasing C¹ depth label, the overlap argument still applies to nominal derivatives: p=√(dD_L/dt), q=√(−dD_R/dt) both contain the same √y′, and the logistic equation for θ=A_L/A_0 has the same K=(p+q)^2/(D_0−D_L−D_R) in nominal time. The solution differs only by its logistic integration constant. The identity “centroid minus **physical** cut coordinate” equals c_1 f−c_2 g, as in the opposite-face calibration proof. Here f and g are determined by the common observed traces; in the reference coordinate they are positive constants times U_R and U_L. For any other positive candidate the resulting y(t) has the form μ̃_0−b U_R(t)+a U_L(t) with a,b>0. Endpoint y(0)=0 gives μ̃_0=bB_0 and y(1)=1 gives the displayed single constraint on a,b, exactly the family above. Once y and both rigidities are fixed, the known-depth positive inverse and balanced stress equation show there are no additional E,σ choices in the stated class.

At any interior t, strict convexity of U_L gives U_L(t)<t U_L(1). Since

    y(t)−t=(a−b)[U_L(t)−t U_L(1)],

one independent interior fiducial depth fixes a−b within the family; in particular if it agrees with the reference it forces a=b=1/A_0. For a fixed reference profile the leverage is bounded below by E_min t(1−t)/2, since U_L″=E≥E_min and the quadratic comparison bounds its gap from the endpoint chord. A fiducial near either face is accordingly weaker. An independently known original neutral-axis position fixes b instead, because the transformed centroid is b B_0; an independently known modulus at the retained reference face also fixes b through Ẽ(0)=E(0)/(bA_0)^3. These conclusions concern gauge identifiability, not the noise in reconstructing reference traces. This is an exact statement with a truly shared label warp for the two specimens. Independent depth errors for the opposing scans, uncertain endpoints, material mismatch or a noisy fiducial need their own treatment.

Run `python3 check.py | cmp - replay.txt` for rational checks of the explicit warp, bending factors, and a nonzero self-balanced residual stress transformation. The proof is not a fit to an instrument drift curve.
