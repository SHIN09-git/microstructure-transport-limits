# Calibration of a rounded-junction coefficient using two primal energies

Research note, author-side proof and reproducible rational certificate. For smooth ordered dual checkerboard roundings at fixed contrast (K=(1+\sqrt2)^2), we certify the signed reflected amplitude through its magnitude:
**0.40627 < B_lo = −B_hi < 0.40675**.
The coefficient is for a unit-radius rounding template and growing potential of unit even-bisector amplitude. No fine-grid PDE, floating-point optimizer, or complementary flux reconstruction is needed for the proof. The interval controls the predesign scale in the [common-radius cubic ambiguity construction](https://github.com/SHIN09-git/microstructure-transport-limits/blob/a74ff5313d0e45a0c76e2de20f0c4ad9f8a69744/ct-hotspot-calibrated-radius-volume/README.md), not an independently measured material parameter. The proof uses the [smooth ordered dual templates](https://github.com/SHIN09-git/microstructure-transport-limits/blob/f2af7dd00739717050831bc5f35bf7483ca0d396/ct-hotspot-physical-center-ambiguity/README.md).

## Bracket from primal energies only

In the disk of radius R≥2 impose the same sharp growing boundary voltage v. Let E_R^0 be its exact sharp-medium energy, E_R^lo and E_R^hi the minimum rounded energies, and N the angular sigma-weighted squared norm of the first mode normalized to one on the even bisector. Wedge eigenvalue γ=1/2. For the first decaying coefficient B_R with an outer zero correction, the conormal work identity gives E_R−E_R^0=−2γ N B_R (derive by projecting outward flux against the growing boundary data). Writing the correction w_R=u_R−v and testing its equation by itself gives E_R−E_R^0=C₀−∥∇w_R∥²_a, where C₀ is the fixed defect energy of v. Zero extension of w_R yields nested subspaces so E_R−E_R^0 decreases to E_∞−E_∞^0 and B_R increases to B∞. Exact rotated planar reciprocity for these shapes gives B∞^hi=−B∞^lo. Therefore
```
(E_R^0 − E_R^lo)/(2γ N) ≤ B∞^lo ≤ (E_R^hi − E_R^0)/(2γ N).
```
Both endpoints may be bounded with **upper** energies, by any conforming trial with trace v and any pointwise upper coefficient envelope. This is the nontrivial benefit of the dual template: neither endpoint needs a computed divergence-free flux.

For completeness the truncation error has an explicit bound. Keep the infinite correction unchanged inside radius one and rejoin its kth angular mode (p_k r^{-\mu_k}) to zero at R using ((r^{-\mu_k}-R^{-2\mu_k}r^{\mu_k})/(1-R^{-2\mu_k})) times p_k. Its exterior energy increment is (2\mu_k N_k|p_k|^2 R^{-2\mu_k}/(1-R^{-2\mu_k})), by direct radial integration or flux. The variational gap lies between zero and the sum of increments. The exterior infinite energy is at most the square forcing bound (int(a-a_0)^2/a,|\nabla v|^2\le (K-1)^2\pi/4), because in the relevant low and high wedges the angular gradient density is respectively Kγ² and γ² times r^{2γ−2}, and total width is π per phase. Since N=Kπ, (0\le B_\infty-B_R\le(K-1)^2/[2K(R-1)]). The certificate below computes upper energies by limits of explicit admissible finite-disk trials; it does not estimate an exact disk solve.

## Explicit envelopes and upper trial energies

Choose the C∞ radial cutoff χ nonincreasing, equal to one for r≤r₀=9999/10000, positive for r<1 and zero for r≥1; take τ=1/2. The low template is everywhere low in r≤r₀ and no more conductive than the sharp medium outside. Thus an upper coefficient envelope is a uniform a=1 core of radius r₀ and sharp outside. For the high template use a uniform a=K core of radius one and sharp outside. The tails and value bound are true for any cutoff satisfying the given plateau; no particular transition discretization is required.

Normalize the core radius to one. For an exterior mixed-sector eigenbasis Φ_j use unit even-bisector normalization. The active roots are γ_j=4 floor(j/2)+1/2 for even j and 4 floor(j/2)+7/2 for odd j. Each Φ_j equals cos(γ_j θ) on the high leg 0≤θ≤π/4 and D_j sin(γ_j(π/2−θ)) on the low leg; D_j=√K for even j, −√K for odd j. Matching, even/odd extensions to the full circle, and the weighted angular eigenproblem yield N_j=Kπ and exact orthogonality. At θ=π/4 the derivative jump J_j has J_j/J_0=2γ_j (−1)^floor(j/2), with J_0²=(2+√2)/4. Prescribe the core trace p=Σ p_j Φ_j and use as interior trial its exact uniform-core harmonic extension. Use exterior background v plus each decaying correction (p_j-\mathbf1_{j=0}), with its finite-R growing image term to force zero correction on the outer boundary. Since these agree on the circle, this is conforming. Scaling the core radius from one to r₀ multiplies energy differences by r₀^{2γ}=r₀.

For the harmonic core expand p in ordinary mixed modes cos(μ_n θ), μ_n=2n+1 on the quadrant. Integrating twice by parts using the matched values and derivative jump,
```
(μ_n²−γ_j²) ∫_0^(π/2) Φ_j cos(μ_n θ) dθ = −J_j cos(μ_n π/4).
```
The angular cos norm is π/4 and cos²(μ_nπ/4)=1/2; multiplying wedge energy by four yields normalized core energy
```
[2a(2+√2)/(Kπ²)] Σ_(n≥0) μ_n [Σ_j p_j (J_j/J_0)/(μ_n²−γ_j²)]².
```
The Euler-orthogonal exterior energy difference normalized by Kπ contributes Σ_j γ_j p_j² −2p₀+1, including the radial flux cross term with v and subtraction of its missing sharp core energy. Thus the displayed core sum plus this exterior term bounds ((E_∞−E_∞^0)/(2γN)). These are conservative certificates, not claims of exact computed endpoints.

## Exact replay

Use the 20 rational p_j listed in the script, separately for a=1 and a=K. Their origin is approximate trial optimization; their efficacy uses only exact rational upper bounding. The first 1024 nonnegative terms are rounded independently upward to a common rational denominator. For μ≥m=2049≥2 max_j γ_j, each denominator ≥3μ²/4, so the omitted sum is bounded by
```
(16/9) [Σ_j |p_j (J_j/J_0)|]² [m^(-3)+1/(4m²)].
```
Machin's formula bounds π via certified alternating terms and √2 is bracketed by exact squared endpoints. Lower B is minus the low primal upper bound multiplied by r₀, upper B is the high primal upper bound (radius one). The displayed decimal endpoints have reporting precision only; the rounded inequalities in the title are rationally certified. This calibrates B for a specified class of smooth shape templates at an ideal field input, not for arbitrary rounded junctions, fixed-size experiments, or fabrication variation.

Run: `python3 check.py | cmp - replay.txt`.
