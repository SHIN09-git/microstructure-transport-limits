# Axial transport turns a triple junction into a nonlocal response operator

Author-checked; not independently reviewed or measured. Extends the [same regular-hexagon core and straight insulating-side arms](https://github.com/SHIN09-git/microstructure-transport-limits/blob/eb8668f6eb86ff29f989a6ce5b8bc31113ee4696/grain-boundary-junction-core/README.md) to nonconstant loads along the junction line. No exchange with surrounding grains is included. The result is an anisotropic scaling model, not a claim that a tested solid electrolyte has this triple-line conductivity.

## Geometry and reduced data

Take the product with the axial circle of length 2π. In the core let the transverse plane conductivity be λ>0 and the axial conductivity ζ_ε/ε², with ζ_ε>0 tending to ζ≥0. Its scaled transverse-area factor is ε², so both contributions survive if ζ>0. In the arms retain isotropic σ_i/ε. Outer potential U_i(z) is constant across arm width, arbitrary in H^(1/2) along the line. For integer Fourier index n let κ=|n|. With terminal and seam amplitudes U_i,d_i, the mean arm energy on a normalized Fourier mode is

    B_i,κ(U_i,d_i) = σ_i κ [(|U_i|²+|d_i|²)coth(κL_i) − 2 Re(U_i conjugate(d_i)) csch(κL_i)]

for κ>0, and k_i |U_i−d_i|² at κ=0. On the fixed hexagon let Q_κ(d) be the minimum, with constant trace d_i on each E_i and natural insulation elsewhere, of

    ∫_D [λ |∇v|² + ζ κ² |v|²].

It defines a symmetric positive matrix Λ_κ (Hermitian energy for complex amplitudes), with Λ_0=λ√3 P. The reduced response minimizes Σ B_i,κ+Q_κ over the seam d separately for every n. For ζ=0 this is precisely the DC core law applied pointwise to the seam along the axis; for ζ>0 it is not.

## Actual thin-domain limit

In each fixed Fourier mode the rescaled arms have energy σ_i∫(|u_x|²+ε^(-2)|u_y|²+κ²|u|²). Jensen separates the mean and transverse fluctuations. The trace at the core of the latter tends to zero in L²: the squared norm is at most C ε times the arm energy by integration along x, transverse Poincaré and zero fluctuation at the outer end (as in the parent). The means have H¹ bounds and convergent endpoint values along subsequences. The core functions have bounded H¹(D) by the gradient bound and an L² trace bound on one side, even if ζ=0; weak compactness and the trace matching yield the limit with constant seam values. Lower semicontinuity gives the reduced lower bound. To obtain the upper bound use the reduced minimizer, no arm fluctuations, and the fixed-core minimizer as the trial even when ζ_ε varies. Its energy tends to the asserted value for every κ. Thus all mode matrices converge; the conclusion includes κ=0 and does not rely on a high-frequency limit in ε.

In fact the full terminal quadratic forms converge in operator norm H^(1/2)→H^(−1/2). For any κ>0 the exact and reduced responses each lie, in the matrix order, between the independent arms with free inner ends and independent arms with zero voltage at inner ends, since core and fluctuation energies are nonnegative, and zero core is an admissible upper trial. Those bounds are diagonal with entries σ_i κ tanh(κL_i) and σ_i κ coth(κL_i). Their difference is σ_i κ·2/sinh(2κL_i); divided by the H^(1/2) weight (1+κ²)^(1/2) it tends to zero uniformly on high modes. Combine this uniform tail bound with finite-mode convergence. It also warns that the high-mode core law below can be hard to see from distant arm terminals.

## High axial modes of the core itself

For ζ>0, put μ=κ sqrt(ζ/λ). As κ→∞,

    Λ_κ / (sqrt(λζ) κ) → I_3

in matrix order/norm. The unit factor corresponds to each side length one. For a lower bound, trim away δ near the two vertices of each E_i, and integrate over inward normal rectangles of depth c δ behind the remaining edge. For sufficiently small δ these rectangles lie in the core and are disjoint; convex polygon geometry and the fixed corner angles give this with c>0 independent of δ. The 1D free-inner-end lower bound is λ μ (1−2δ) tanh(μ c δ)|d_i|². Set δ=μ^(−1/2). Drop all energy outside these rectangles.

For the upper bound use, near each E_i, d_i exp(−μ dist(x,E_i)) times a smooth distance cutoff equal to one at the side and supported within a fixed small distance not touching the other two electrodes. Supports are disjoint. The distance function has gradient magnitude one almost everywhere off the edge, and the part of the parallel-area derivative within the interior is bounded by 1+C r at distance r: a unit-width strip contributes length one and the two endpoint arcs contribute at most 2πr. Coarea bounds the normalized energy by

    λ |d_i|² ∫₀^∞ 2 μ² exp(−2 μ r)(1+C r) dr + O(λ e^(−c μ)(1+μ)²)
    = λ |d_i|² (μ+O(1)).

There is no required boundary condition on the insulating edges for an upper trial. Combining the upper and lower gives the assertion without assuming the off-diagonal entries vanish exactly.

In particular a DC matrix plus a local line-conductance term proportional to κ² cannot give this core response at all frequencies. More generally, any finite system of linear line variables whose eliminated impedance entries are rational functions of κ² cannot exactly reproduce this asymptotic: a nonzero rational function has an integer power asymptotic in κ², whereas a diagonal entry here grows as (κ²)^(1/2). This rules out that exact class, not finite-band approximation, arbitrary rational approximations, or identification from outer terminals. Replacing full core geometry by a single junction potential is a modeling choice whose validity depends on drive scale and the axial/transverse scaling.

Run python3 check.py and compare replay.txt. The exact rational test checks the bounds for normalized one-dimensional arms, not the hexagon PDE.
