# Segmented current readout: a sharp cubic alias and exponentially accurate collar subtraction

Author-side checked step-current result; not an electrode implementation or independent review. Layered Fourier forward modeling and mimicking continuum measurements from electrodes are known; see [Borcea–Ortiz](https://doi.org/10.1088/0266-5611/15/2/011) and [Garde–Hyvönen](https://doi.org/10.1007/s00211-020-01170-8). The latter treats point and complete electrodes in two dimensions, not the idealized current-density boundary used here. This note isolates the exact scalar aliases of a segmented sinusoidal **prescribed current density**, and gives a collar subtraction that does not need the host conductivity if two grids are read. It is a step toward the Fourier-mode readouts in the [top-only layered protocol](../layer-depth-generic-top-only-modes/README.md), not a proof that real equipotential electrodes realize them or that their allowed wavenumbers are generic.

## Exactly what is measured

Use a flat laterally periodic slab, top prescribed current density, bottom grounded. Layered real normalized coefficient r(t)>0 depends only on depth t∈[0,1]. In periodic lateral variable θ∈[0,2π), normalized physical wavenumbers are q_m=κ |m| for some fixed κ>0. The top modal voltage gain is Z(q)=1/Y(q), with the positive scalar Y of the top Dirichlet experiment. For N≥3 equal cells centered at θ_j=2π(j+1/2)/N, prescribe constant cell density equal to cos θ_j and read each **cell-average** voltage, then take its weighted average S_N with those same weights. A real metal electrode with contact impedance instead enforces a different mixed boundary problem; there are no gaps, unknown current profiles, contact offsets or parasitics in the present model.

With Fourier normalization (1/2π)∫, the m coefficient of the step pattern is sinc(πm/N) times the midpoint discrete Fourier coefficient of cos θ_j. Among integers it is zero except m≡±1 mod N, and if A_N=sin(π/N)/(2π/N), its modulus for those m is A_N/|m|. This follows directly by integrating on each cell, then summing the root-of-unity series. Since distinct lateral modes do not mix, Parseval gives the exact normalized measured gain
S_N/(2 A_N²) = Z(κ)+∑_{m≥2, m≡±1 mod N} Z(κm)/m².
An arbitrary per-cell average voltage error bounded by ε contributes O(ε) to this aggregate, uniformly in N: the step weights have absolute value ≤1, the average uses weight 1/N, and A_N is bounded below for N≥3.

## Raw alias bound and known-collar correction

If r∈[r_min,r_max] with both bounds positive, comparison with the two constant profiles gives 1/[q√r_max coth(q√r_max)]≤Z(q)≤1/(q√r_min). These follow by ordering Dirichlet energies. Therefore raw alias bias is **positive Θ(N⁻³)** for fixed κ, uniformly in the depth profile under these bounds: upper sum of 1/m³ over ℓN±1 is ≤18 N⁻³; lower take m=N−1. Thus matching the discrete fundamental bin alone misses a sharp systematic effect despite ideal current control.

Now suppose r=a in the entire known top collar t∈[0,ρ], with ρ>0. The collar reflection obeys |R(q)|≤exp(−2q√aρ), since the positive suffix admittance has reflection modulus ≤1 and the collar propagates it by that factor. Hence
|Z(q)−1/(q√a)| ≤ 2 exp(−2q√aρ)/[q√a(1−exp(−2q√aρ))].
Put B_N=∑_{m≥2,m≡±1 mod N} m⁻³. Subtracting B_N/(κ√a) from the measured normalized gain leaves absolute alias error at most
36 exp(−2κ√aρ(N−1))/[κ√a N³(1−exp(−2κ√aρ(N−1)))].
The coefficient B_N is deterministic, with certified tail obtainable by an integral comparison on its positive summands. The exponential term expresses shielding of the deeper layers from the alias band; the algebraic raw error comes mostly from a calibratable top collar, not the buried specimen.

## Unknown collar coefficient: eliminate it with two grids

Assume only that a lies in a fixed known positive interval and the collar has depth at least ρ. Use N and 2N cells with the same target κ on the **same material and boundary calibration**, giving normalized reads T_N and T_2N. They are Z(κ)+B_N/(κ√a)+e_N and Z(κ)+B_2N/(κ√a)+e_2N. Each paired alias index 2ℓN±1 is at least (7/4)(ℓN±1) for N≥3, hence B_2N/B_N≤(4/7)³. The estimate
(B_N T_2N−B_2N T_N)/(B_N−B_2N)
cancels the unknown coefficient with uniformly bounded noise amplification, and retains the exponential-alias bound, uniformly over that interval of a. This is an observable gain estimate. It is not an independent determination of the collar a with uniformly bounded noise: in estimating that coefficient division by B_N−B_2N amplifies errors on the scale N³. Reciprocity turns Z(κ) into an admittance at fixed κ with stable constants on the admitted positive range. Whether those constants and the ideal current assumption are practical is a separate measurement question.

Run `python3 check.py | cmp - replay.txt` for exact tests of a rational collar transmission example and the robust two-grid weights. The spreadsheet-free checker checks assumptions of the ideal model, not physical contacts.
