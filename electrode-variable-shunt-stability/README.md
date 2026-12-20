# Variable calibrated shunt profile: electrode depth ambiguity and the same optimal finite-band rate

Author-checked theorem in an ideal two-rail electrode line, not independently reviewed and not an estimate from actual cells. This removes the constant resistance-depth shunt assumption of the [first electrode theorem](https://github.com/SHIN09-git/microstructure-transport-limits/blob/4ba257a0274967c7b4fcd625b8b48c90fbefe5ff/electrode-rail-depth-ambiguity/README.md) and [matching finite-band bounds](https://github.com/SHIN09-git/microstructure-transport-limits/blob/0e85cf4cbcaa7e6f8f13367eac7727769544d599/electrode-rail-optimal-band-recovery/README.md). The **shape** of the shunt is known, smooth and positive; its frequency dependence is still a common calibrated scalar q. An unknown spatial-frequency chemistry is not covered.

Normalize resistance depth t∈[0,1]. Suppose y_q/R=q b(t) with known smooth positive b, put a=1/b, and with prescribed ionic endpoint currents j_0,j_1 let ℓ be the A-harmonic interpolant for A=−(a v')'. For θ the unknown electronic resistivity fraction, the variational impedance is the minimum of

    ∫ [(p−θ)²+θ(1−θ)+(a/q)(p')²].

Write λ_n,ψ_n for the Dirichlet eigenvalues and real L²-normalized eigenfunctions of A, and ℓ_L,ℓ_R for A-harmonic functions with endpoint pairs (1,0),(0,1). After subtracting the known endpoint derivative term q⁻¹∫a(ℓ')², the spectrum is

    ∫ θ(1−θ) + ∑_n [λ_n/(λ_n+q)] |θ_n−ℓ_n|².

This follows because aℓ' is constant and is derivative-orthogonal to the zero-boundary correction. Green's identity gives (ℓ_L)_n=a(0)ψ_n'(0)/λ_n, never zero by ODE uniqueness. Thus the electronic-only and ordinary cross-rail spectra identify θ exactly, just as in the constant model. Known R(z) identifies the physical depth map; otherwise t itself is the recovered coordinate.

A single cross-rail spectrum still permits strictly monotone positive alternatives with equal rail totals. To construct them, choose a fixed finite set S of more than three modes, let d₀=ε(1/2−ℓ_L), and set θ_ref=ℓ_L+d₀−Proj_S d₀. For small positive ε this is within (0,1) at both endpoints and strictly decreasing: the correction has a bounded derivative of order ε and ℓ_L' is strictly negative. Choose nonzero h supported on S, orthogonal to 1, t and 1−2θ_ref, and reduce its amplitude. The two profiles θ_ref±h change only the signs of the selected coefficients of θ−ℓ_L; the constant term, totals and first moments agree. The known varying b and total resistivity need not be changed.

## Spectral controls for heterogeneous b

With the Liouville coordinate x=∫_0^t a^(-1/2) and multiplication by a^(1/4), A becomes −d²/dx²+V(x) on a finite interval with Dirichlet ends and smooth bounded V. The unitary transform and its inverse preserve H^s up to fixed constants. The min–max principle gives λ_n=(π n/L)²+O(1). Thus λ_n≍n² and |λ_j−λ_n|≥c|j²−n²|: the bounded perturbation suffices for large gaps, and simplicity handles the remaining finite pairs. For the normalized Schrödinger eigenfunctions, left and right derivatives have leading amplitudes of order n and sign ratio (−1)^n, up to relative O(1/n) (choose left derivative positive). Indeed the solution starting with derivative one is sin(kx)/k plus its Volterra integral against sin(k(x−y))V(y)/k; Gronwall yields O(k⁻²) error in value and O(k⁻¹) in derivative, and λ_n gives k_n L=nπ+O(1/n). Normalize using the sine L² norm. Consequently |(ℓ_L)_n|≍1/n and ||ψ_n'||_∞≤Cn after the fixed coordinate transform.

## Matching finite-band upper and lower bounds

For integer s≥2 and a bounded ordinary H^s class of profiles, both terminal spectra observed to deterministic absolute error δ on the same prespecified calibrated ray segment give minimax L² order

    (log log(1/δ)/log(1/δ))^s,

for fixed known b. Nothing here asserts stability when b must also be inferred.

**Upper.** In the rational filters of the constant model replace the nodes by x_n=1/λ_n. With M a sufficiently large constant times N, the tail-product ratio for n≤N is still exponentially small: ∏_{j≠n,j≤M} x_j/|x_n−x_j| = ∏ λ_n/|λ_j−λ_n| ≤ C^M·2n^(2M)/[(M−n)!(M+n)!]. The denominator factors for q on a fixed positive-real or positive-imaginary ray have modulus at least one for x≥0. Fixed spaced samples, the spectral gaps and the same partial-fraction formula give noise amplification exp(C M log M). The nonzero harmonic-reference coefficients cost at most an extra factor C N on inversion.

For the ordinary Sobolev tail statement in the Liouville coordinate, integrate by parts with H=−d²/dx²+V. The first s integrations give finite endpoint contributions H^k f(0) φ_n'(0)/λ_n^(k+1), H^k f(L) φ_n'(L)/λ_n^(k+1), 2k+1≤s, plus a remainder of order λ_n^(−s/2) times a Bessel sequence. For even s the latter is the spectral coefficients of H^(s/2)f. For odd s integrate once weakly: normalized derivative pairings are Bessel because H^(−1/2) maps L² boundedly to H¹, and the bounded potential term is lower order. On the block [N/2,N], after multiplying boundary columns by N^(2k+1), their empirical Gram matrix tends to a positive definite matrix: the two endpoint columns have opposite parity signs and each side's limiting columns are independent inverse powers of n/N. This bounds the endpoint coefficients by the observed low-mode ℓ² discrepancy plus the Bessel remainder, exactly as with the sine block; summing inverse-power tails gives ||f||₂≤C(||f_(≤N)||₂+N^(−s)||f||_(H^s)). Choosing N a small constant times log(1/δ)/loglog(1/δ) proves the upper bound with smoothness in physical resistance depth as claimed.

**Lower.** Fix a smooth strictly monotone positive baseline θ₀. In a block of >3N+3 modes with n comparable to N choose real amplitudes h_n satisfying N inverse-node moment cancellations for **each** of the three coefficient sequences θ₀,n, (ℓ_L)_n, (ℓ_R)_n:

    ∑_n d_n h_n x_n^k=0,    k=0,…,N−1,   d∈{θ₀,ℓ_L,ℓ_R}.

Also impose ∫h=∫t h=∫(1−2θ₀)h=0. A nonzero choice exists by dimension. Normalize ||h||₂=ρ N^(−s) with small fixed ρ. Spectral elliptic estimates for this band give uniformly bounded H^s, and ||h'||∞≤C N^(3/2)||h||₂ using the eigenfunction derivative bound, so θ₀±h preserve positivity and monotonicity. For arbitrary bounded terminal currents, their spectral difference is linear in h (the quadratic terms agree), and the linear spectral coefficients are a combination of the three cancelled sequences. Taylor expansion on any bounded complex q set gives difference ≤C N^(−s)(C_Q/N²)^N by Cauchy–Schwarz and the geometric remainder. A common midpoint transcript under deterministic errors therefore hides their L² separation at the claimed rate. In this arbitrary-b lower bound the ordinary spectra need not be *exactly* equal; all terminal traces are uniformly close. The separately constructed finite-mode exact ambiguity above addresses the single-port exact case.

Run `python3 check.py | cmp - replay.txt`. It rationally checks simultaneous moment cancellation and three transform bounds on synthetic separated nodes; this is an algebra diagnostic, not a battery spectrum or a numerical verification of the Sturm–Liouville estimates.
