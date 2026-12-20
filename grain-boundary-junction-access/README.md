# First-order junction resistance: when the constant-voltage core misses the correction

Author-checked, not independently reviewed or measured. Uses the [same straight arms and regular hexagon](https://github.com/SHIN09-git/microstructure-transport-limits/blob/eb8668f6eb86ff29f989a6ce5b8bc31113ee4696/grain-boundary-junction-core/README.md), scalar DC response, no exterior exchange, and fixed positive arm parameters. All energies are per unit junction length in the translation-invariant prism interpretation. The literature and scope remain those of the parent; the regular-polygon core response is not new.

## Exact replacement of the arms

Let g_i be the core voltage trace on side E_i. Write g_i=d_i+z_i, with d_i the side mean and z_i of mean zero. Use orthonormal cosine coefficients z_in on the rescaled unit side. Write Q(g) for the fixed unit core's minimum energy with these traces and other sides insulated; its symmetric bilinear form is denoted Q(g,h). The core response for constant sides is Q(d)=dᵀΛd. Set K=diag(k_i), k_i=σ_i/L_i. Then the exact full-domain energy is the infimum over seam traces g of

    Σ k_i(U_i−d_i)² + λ Q(g) + ε^(-1) S_ε(z),
    S_ε(z)=Σ σ_i nπ coth(nπ L_i/ε)|z_in|².

Indeed the mean mode is affine in each arm, and the nonconstant modes are hyperbolic sines vanishing at the outer end. The mode energy at fixed seam value is the boundary derivative of the normalized finite-arm solution. In particular let S replace every coth by one; S_ε/S on the mean-zero space is in [1,1+C exp(−2π min_i L_i/ε)] for small ε.

The trace domain consists exactly of the product of H^(1/2)(E_i). To verify sufficiency of the local face norms, reflect each face trace into adjacent insulated perimeter segments, cut it off within these segments, and sum extensions on disjoint neighborhoods of the three separated faces. Reflection on intervals and multiplication by a smooth cutoff preserve H^(1/2); the polygon has a bounded Lipschitz trace right inverse. Hence Q(g)≤CΣ||g_i||_(H^(1/2))². In the other direction Q controls this product norm modulo common constants by the core Poincaré and trace inequalities. Consequently the zero-mean cosine characterization of H^(1/2) applies; for instance it follows by even reflection on the circle of length two and the Fourier characterization. Boundedness through a corner is a statement about trace extension, not a pointwise value requirement.

## Fixed finite core: exact leading correction

Fix λ>0, and let d* minimize F_λ in the parent. Let f denote the outward flux on the three sides of the unit core under constant d*, and f_in its cosine coefficients for n≥1. The parent's regular-corner argument gives f in L². For any seam perturbation, the cross term of F from the mean cancels by the reduced stationarity equation, and the remaining cross term is 2λ⟨f,z⟩. Dropping nonnegative mean and core perturbation energies, then minimizing in z, gives an upper bound on the loss equal to

    ε λ² A_ε(f),    A_ε(f)=Σ |f_in|² tanh(nπ L_i/ε)/(σ_i nπ).

Conversely choose zero mean perturbation and its exact minimizing nonconstant component, with coefficients −ελ f_in tanh(nπ L_i/ε)/(σ_i nπ). The extension bound yields core perturbation energy at most C ε²λ³||f||², with no arm penalty beyond the already minimized terms. Therefore

    0 ≤ ελ² A_ε(f) − (F_λ−E_ε,λ) ≤ C ε²λ³ ||f||².

In particular the leading correction for fixed λ is ελ² A(f), where A replaces tanh by one. If PU≠0, the reduced d* is not constant (otherwise stationarity forces U constant), and its core solution is not constant. A harmonic function constant on a straight side and with constant normal derivative there would equal an affine function in the interior by reflection and uniqueness for analytic Cauchy data on that side; an affine function with constant values on two nonparallel sides must be constant. Thus at least one nonconstant flux coefficient is nonzero, and the leading loss is strictly positive.

## Core and arms both of order 1/ε

Let λ=β/ε with β>0 fixed. Put c = (Σ k_i U_i)/(Σ k_i), I_i=k_i(U_i−c), and F∞=Σ k_i(U_i−c)². Then ΣI_i=0. Substitute g=c+ε v and write m for the mean vector of v and w=v−m. The preceding exact arm elimination gives

    F∞−E_ε,β/ε = ε sup_v [2 I·m − β Q(v) − S_ε(w) − ε mᵀK m].

The limiting resistance functional is

    R_β(I)=sup_v [2 I·m − β Q(v) − S(w)].

The supremum has a maximizer modulo constants by coercivity and the trace statement; choose its common voltage shift to make Σk_i m_i=0. Comparing the same maximizer in both formulas and bounding its norm by C_β|I| proves

    0 ≤ ε R_β(I) − (F∞−E_ε,β/ε) ≤ C_β ε² |I|².

The constant need not be uniform as β→0. If one *forces* constant seam voltages, w=0 and R becomes R_lump/β with R_lump=IᵀΛ^†I and † the inverse on mean-zero vectors. This underestimates R_β for I≠0: at that constant-only maximizer, the nonconstant flux of the corresponding harmonic core is nonzero by the straight-side argument. An arbitrarily small mean-zero face perturbation opposite to a nonzero flux coefficient increases the objective to first order, while S and the quadratic core change contribute only at second order after its linear cross term. Thus even a core with the *same* conductivity scaling as the arms admits a genuinely nonconstant spatial access contribution at first order, despite common voltage at leading order.

## The two limits of the resistance functional

For notation let d₀=Λ^† I and f₀ its unit-core outward flux. Minimizing Q(m+w) over the constant-face vector m defines a nonnegative quadratic form Q_tilde(w). Completing this finite-dimensional mean square gives the exact identity

    R_β = R_lump/β + sup_w [−2⟨f₀,w⟩−S(w)−β Q_tilde(w)].

Taking β↓0 gives R_β−R_lump/β→A(f₀), because the optimizer of the two-term zero-β problem has coefficients −f₀,in/(σ_i nπ) and admissible trace; using it in the positive-β problem loses at most βQ_tilde of that trace. For β↑∞ rescale v by 1/β: β R_β increases to R_N=sup_v [2I·m−Q(v)]. Here R_N is the unit core energy under prescribed constant outward flux I_i on side E_i (side length one) and zero on insulated sides. A finite-energy maximizer exists modulo constants by zero total current, trace and Poincaré; including its finite S term bounds the convergence error by O(1/β). The two different limits are voltage-controlled and flux-controlled core problems. This distinction is mathematical, not a claim that the extra coefficient can yet be inferred from a given battery's measurements.

Run python3 check.py and compare replay.txt. Its exact rational small-mode test is a check of elimination, signs and β scaling, not a numerical solution of the hexagon PDE.
