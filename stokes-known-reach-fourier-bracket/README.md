# Two-sided Fourier-data transport enclosures at known positive reach

Author-side self-checked analytical note, not peer reviewed. Goal: bound a periodic material's effective conductivity or no-slip Stokes permeability from **registered complex phase Fourier coefficients** and a known lower bound on interface reach. This is not reconstruction from intensities, proof of the geometric prior, or a low-cost acquisition claim. For signed-distance/indicator smoothing and threshold dynamics see [Esedoğlu, Ruuth and Tsai](https://doi.org/10.1016/j.jcp.2009.10.002). We use a finite-band kernel and static enclosures, not mean-curvature evolution. The [unconditional one-sided Fourier Gram bound](../stokes-fourier-gram-upper/README.md) uses no reach prior and has a different rate and guarantee.

## 1. Deterministic geometry certificate

Let P be an open pore phase in a unit three-torus with C² boundary and two-sided periodic interface reach at least ρ∈(0,1/8]. Both phases are nonempty. Let d(x) be the signed distance, positive in P, and put P_t={d>−t}. Use the product kernel on R³,
```
κ(y) = ∏_(j=1)^3 sinc(π y_j)^8 / I³,   I=151/315,   sinc u=sin(u)/u,
```
with its h-scaled periodization on the torus, h≤ρ/16. The Fourier support is |n|∞≤4/h. Observe the corresponding finitely many phase Fourier coefficients c_n with bounded errors ε (or use individual certified errors ε_n). Replace each by its observed value, average conjugates if necessary, and form the filtered real field g̃. If E=Σ_n |κ̂(h n)| ε_n, then ||g̃−κ_h*1_P||∞≤E. In particular E≤(8/h+1)³ ε under uniform errors.

Set b=1200 h/ρ+E, take b≤1/1024, set δ=128 h b, and let
```
P^- = {g̃>1/2+2b},      P^+ = {g̃>1/2−2b}.
```
Then
```
P_{−δ} ⊂ P^- ⊂ P ⊂ P^+ ⊂ P_{+δ}
```
(up to boundary sets, or with strict threshold inequalities as written). The explicit constants are conservative.

Here is a uniform estimate behind the inclusions. Normalize sinc with the given π convention; multiplying eight transforms of interval indicators gives a degree-seven compact B-spline, attaining I at zero. Also κ≤10 max(1,|y|)^−8, using the largest coordinate for |y|≥1. In the Euclidean ball |y|≤1/4 one has κ≥1/4 by the Taylor lower bound on sinc. For any unit n the half-space profile H_n(u)=∫_{n·y<u}κ(y)dy thus satisfies H_n(0)=1/2 and derivative ≥1/32 for |u|≤1/8 (inscribed ball cross-sections). Neither statement needs orientation alignment of the kernel.

For |d(x)|≤ρ/4 and |hy|≤ρ/4, Hessian control of signed distance in the reach tube gives |d(x−hy)−(d(x)−h n·y)|≤h²|y|²/ρ. Label disagreement lies in |n·y−d(x)/h|≤(h/ρ)|y|². Inside the unit ball, its kernel mass is ≤20π h/ρ. On dyadic shells 2^j≤|y|≤2^{j+1}, use a slab of width ≤2(h/ρ)2^{2j+2}, cross-sectional area ≤π 2^{2j+2}, and κ≤10·2^(-8j); summing gives ≤320π(16/15)h/ρ. The omitted tail |y|>ρ/(4h) adds at most 8π(4h/ρ)^5, leaving total <1200 h/ρ. Outside |d(x)|≤ρ/4, the local label is immediately constant in an x-ball of radius ρ/4, giving this same small tail relative to the pure value. Thus near the interface compare to H_n(d(x)/h), with error ≤b after observations. At distances d(x)≥δ or ≤−δ the half-space departure from 1/2 is at least 4b; this follows from δ/h=128b≤1/8 and monotonicity past that interval. The strict threshold margins and inclusion follow. This method needs a known reach lower bound; a successful-looking threshold segmentation does not verify reach.

## 2. From set inclusions to certified tensor intervals

For no-slip Stokes let K(Q) denote the fixed-volume periodic cell tensor with fields extended by zero outside pore mask Q. The variational space is nested when Q increases, so K(P^−) ⪯ K(P) ⪯ K(P^+). For a scalar phase pair a≤b_c, assign the higher conductivity b_c in P. Then by monotonicity of scalar cell minimization the same enclosure order holds for effective conductivity. Assignment of which phase is more conductive must be known independently. If PDE solvers are used, endpoints also need their own numerical error controls; the statement is about exact variational endpoints.

Their relative directional width is O_ρ(δ) for no-slip Stokes, and O_ρ(δ) uniformly in the constituent contrast for scalar conduction. Here is a justification that does not assume derivatives of the curvature. Extend the signed-distance gradient with a smooth **scalar cutoff in distance** to a periodic Lipschitz vector field supported in |d|<ρ/2, agreeing with ∇d on |d|<ρ/4. Its Lipschitz bound is O(1/ρ). Mollify it at a sufficiently small universal multiple of ρ. The resulting smooth field X has |X|≤1, X·∇d≥1/2 on |d|≤ρ/8, ||DX||≤C/ρ and ||D²X||≤C/ρ². Its flows Φ_t and Φ_(−t) at t=2δ satisfy
```
Φ_t(P) ⊂ P_{−δ},        P_{+δ} ⊂ Φ_(−t)(P).
```
For points near a boundary follow the signed distance along the flow or its inverse; it moves monotonically at speed at least 1/2 in the collar. Far points cannot cross because the flow speed is at most one. The smaller t assumed here keeps these integration segments within the collar when needed. This gives the required geometric squeeze without differentiating the raw normal map twice. The flow and inverse have DF−I=O(δ/ρ), D²F=O(δ/ρ²), by the differential equations for these derivatives.

For conductivity pull back affine-periodic scalar potentials through F. It preserves the macroscopic affine gradient and matches both coefficients by phase, so distortion in the quadratic energy is at most 1+O(δ/ρ), with no dependence on a/b_c. In the Stokes problem the push-forward u_F(F(x))=DF(x)u(x)/det DF(x) preserves divergence, zero support and the vector mean: ∫DF u=∫u by periodicity and divergence freedom. The derivative energy is bounded by multiplying the old gradient norm by 1+O(δ/ρ) and adding O(δ/ρ²)||u||. A ball of radius comparable to ρ inside the solid follows from two-sided reach, so the periodic Poincaré estimate for zero-extended fields controls ||u|| by ||∇u|| with a ρ-dependent constant. The same estimates hold for the inverse; comparison via the energy-per-flux quotient gives relative quadratic-factor bounds in every direction, including zero permeability directions. No spurious nonzero lower bound in an impermeable direction is inferred.

In exact-data ideal arithmetic, h proportional to 1/N gives geometric offset and relative-width upper order O_ρ(N⁻²) using the full corresponding moment box. With independent prior geometry as above and deterministic uniform moment error ε, balancing δ=O(h²/ρ+ε h⁻²) gives O_ρ(√ε) for tiny ε. These conservative sufficient bounds may use too many modes for a practical instrument. They are not minimax rates, do not cover correlated position errors, and do not depend on fabricated tolerances. The [smooth slit blind-band pair](../stokes-smooth-fourier-indistinguishability/README.md) shows a different obstruction of order N⁻³; the two orders leave a gap.

## Verification

Run `python3 check.py | cmp - replay.txt`. The elementary plane-and-tail constants, compact spline normalizer, and one conservative parameter example are verified in rational arithmetic. The replay explicitly reports that this ample full-box count is not a recommended experimental configuration. No measurement or PDE solve is asserted.
