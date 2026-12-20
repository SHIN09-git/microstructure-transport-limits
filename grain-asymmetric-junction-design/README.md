# Asymmetric triple-junction probes: two independent angular shifts per family, and the optimal stiffness exponent

Research draft, author checked; no independent review, detector test, or experiment.

The [symmetric weighted probe](https://github.com/SHIN09-git/microstructure-transport-limits/tree/4cdc2ad8966b82ffa5c9a5039bfdfca3b27121f2/grain-triple-angle-resolution) gives stiffness rate ε^(s/(s+2)) from its one independent orientation gap. A genuinely asymmetric calibrated triple supplies two independent angular shifts. We construct an explicit set of m such probe families with sharp stiffness order
```
ε^(s/(s+1+1/(2m))).
```
This is optimal in exponent among fixed m rotating strict-triangle families with a common angular factor, even if the fully equal-type data are also supplied. This is a geometric test *against isotropy*, not a pairwise nonlinear inversion of two arbitrary anisotropic families. The test setting and origins of the equilibrium equations are described in the linked draft, with [Morawiec's capillarity-vector inversion](https://doi.org/10.1016/S1359-6454(00)00126-9) as context.

## Model and symbols

Assume the planar even positive mean-one energy γ, bounded positive stiffness ρ=γ+γ'', and known common γ factor up to specified positive weights for each independently prepared triple. For family j choose reference offsets δ_{j,0}=0, δ_{j,1},δ_{j,2}, weights a_{j,l}>0 such that Σ_l a_{j,l}exp(iδ_{j,l})=0 with a strict triangle. The actual geometric observables are all labeled equilibrium angles indexed by the first orientation θ; when each differs by <=ε from that isotropic reference, the weighted Hoffman–Cahn force at the reference angles is O(ε) by bounded stiffness.

Put z_l=exp(inδ_l), b_l=a_l exp(iδ_l) and suppress j. For even n≥2, the pair of force residual coefficients at frequencies 1+n and 1−n has the energy factors (1−n)γ_n and (1+n)γ_{−n}. The remaining pair of multipliers has norm comparable to ||(z₁−1,z₂−1)||₂: apply
```
[ b₁     b₂   ] [z₁−1]       [ W_+(n)         ]
[ conj b₁ conj b₂] [z₂−1]  =  [ conj W_−(n)    ]
```
which is nonsingular by the strict triangle. This uses both positive and negative energy Fourier modes of the real function γ, not two duplicated observables from a symmetric probe. Since γ_n=ρ_n/(1−n²), the combined m-family squared force norm is comparable to the sum of |ρ_n|²/n² times Σ_(j,l≥1)|exp(inδ_(j,l))−1|². Constants may depend on the fixed weights. This exactly locates the conditional inverse's small divisors.

## Explicit well-separated shifts for m families

Let d=2m, θ₀=2^(1/(d+1)), and define normalized shifts α_l=δ_l/(2π), l=1,…,d, by adding (θ₀^l−1)/100 to rational base 1/3 for odd l and 2/3 for even l. Pair successive l in one family. The small offsets are strictly inside (0,.01); each pair gives a strict triangle with the central direction: take a₁=−sinδ₂, a₂=sinδ₁, a₀=−a₁cosδ₁−a₂cosδ₂, all positive since both other cosines are negative. The angles are explicit and no material-specific prior on their realized weights is asserted.

For all n≥1 these shifts satisfy max_l ||nα_l||_(ℝ/ℤ)≥c n^(−1/d). Proof:
1. For integer vector A=(A₀,…,A_d) not zero, H=max(1,||A||∞), |A₀+ΣA_l α_l|≥c H^(−d). Indeed multiply by 300 to get a nonzero integer polynomial in θ₀ of degree≤d (irreducibility of X^(d+1)−2 by Eisenstein at 2). Its algebraic norm is a nonzero integer and the other d conjugate evaluations are O(H).
2. Let p_l be nearest integers to n α_l, errors ≤u. Among more than n grid points of d-dimensional size O(n^(1/d)), there are two with the same Σ A_l p_l mod n. Take their nonzero difference, and A₀=−Σ A_l p_l/n, so H≤C n^(1/d). The previous displayed linear form is bounded *above* by C n^(1/d)u/n, and the norm bound is ≥c/n, giving u≥c n^(−1/d).

Consequently the stiffness force multiplier is uniformly bounded below by c n^(−(1+1/d)). Project to n≤N and use the fixed H^s norm prior on ρ for the omitted tail. Low degrees contribute O(N^(1+1/d) ε) and the tail O(N^(−s)), establishing the rate. In particular m=1 gives ε^(s/(s+3/2)), better than the symmetric one-parameter design. It is a meaningful distinction only if the two weighted angles in the asymmetric protocol can be calibrated independently.

For finite uniform angular grids of M points per family, a sufficient bound is
```
||ρ−1||₂ ≤ C[N^(1+1/d)(ε+M^(−(s+1))) + N^(−s)],   2N+4 < M.
```
To see the extra term, the true force residual belongs uniformly to H^(s+1); the normalized angular DFT aliases each frequency k into k+rM, r≠0. Cauchy–Schwarz with weights |k+rM|^(2(s+1)) and summation over distinct low-mode residue classes bounds their joint aliasing by C M^(−(s+1)). Since s+1>1/2, sampling these continuous residuals is legitimate. Discrete uniform angle deviations imply O(ε) at every force-grid point and hence in normalized DFT L². No optimal finite reading count is asserted.

## Attainment and no faster exponent for a fixed number of families

For any d shifts, simultaneous Dirichlet approximation follows by putting the fractional vectors k(α₁,…,α_d) into Q^d boxes of side 1/Q and subtracting two among Q^d+1, giving n≤Q^d with max discrepancy ≤1/Q. For our explicit badly approximable design, the lower bound forces n≳Q^d, so the frequencies of small simultaneous discrepancy exist at every order of magnitude. To make the ordinary equal-type angles invisible too, do the same construction with 6α (which still has the norm bound) and use n divisible by six.

At such frequencies perturb γ by d₀ n^(-(s+2))cos(nθ), with fixed small d₀>0. It has valid positive bounded stiffness and H^s budget, stiffness L² gap ≍n^(−s), and comparison force residual uniformly O(n^(-(s+1+1/d))). Every actual labeled angle family shifts at most this much: each strict isotropic triangle has a nondegenerate Jacobian in the second and third angles, uniformly with respect to rotation, and the perturbation is C² small so the quantitative inverse function estimate applies. Far-away zeros are excluded by compactness outside the two reference orderings. Equal-type angles are exactly unchanged and unknown mobility can be compensated to preserve all unforced speed slopes. The pair thus shares an admissible noisy record at this scale, proving the matching lower law for the proposed design.

With any other fixed m tuple of such weighted families, Dirichlet still supplies an unbounded subsequence of n divisible by six with discrepancies ≲n^(−1/d), unless there is a common exact period, which makes ambiguity worse and gives infinitely many exact perturbations. On that subsequence the same lower construction rules out a strictly better uniform power of ε. This does not claim optimality among geometrically richer measurements, adaptive settings that vary with ε, non-shared angular factors, or simultaneous direct force/energy observations.

Run `python3 check.py | cmp - replay.txt`. Checks validate the two-multiplier identity and a minimal algebraic design example; the Dirichlet and algebraic norm arguments are analytical. No instrument tolerance, experimental result, priority or journal tier is claimed.
