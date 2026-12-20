# Uniform resolution when the AT2 scan length is small or selectable

Research note, author checked, not peer reviewed. This extends [the fixed-length deterministic scan theorem](../optimal-finite-pinned-crack-scan/README.md) to give constants that do not break down as the positive, supplied damage regularization length shrinks. The length is a model parameter, not generally an independently tunable physical experimental setting.

Keep the fixed nondegenerate one-dimensional Hölder prior with 0<β≤1, physical coordinate registration and absolute error δ. For a fixed chosen length 0<λ≤1, from n pinned-energy readings the minimax error in either L∞ or L¹ has order
```
n^(−β) + δ + (λ² δ)^(β/(β+2)),
```
with constants uniform in λ. The upper estimate uses a prescribed uniform physical grid and the lower permits deterministic adaptive **positions** at this fixed λ. At fixed λ use δ=0 by continuity. There is also a two-length-design consequence: even with all pin positions and arbitrarily many lengths ≥λ_min∈(0,1] available, bounded adversarial noise imposes a worst-case error of at least order
```
δ + (λ_min² δ)^(β/(β+2));
```
the full scan at λ_min attains that order. The last statement is a noise lower bound for arbitrary lengths, not a finite noiseless count claim when different λ may be queried.

## 1. Small length acts as a uniformly accurate direct probe

Every half-line minimizing profile obeys `|u(x)|≤ exp(−m|x−s|/(Mλ))` and `|u'|≤ M|u|/(mλ)` by the bounded impedances. Compare the profile energy to the constant weight a(s) with the error term `C |x−s|^β` weighted against these exponential bounds. Using the constant-profile trial in the other direction gives
```
sup_s |E_λ(s)−a(s)| ≤ C λ^β .
```
Thus direct use of the grid achieves error ≤C(n^(−β)+δ+λ^β); this is sufficient when the smallest resolution in the measurement dominates the length.

## 2. A length-uniform comparison at scales below λ

For two candidate coefficients fitting the same data, let b=∥a_1/a_2−1∥∞, use the resistance coordinate y of a_1 and set R=a_1/a_2 and l=log E_1−log E_2. Multiply the [exact difference equation](../holder-noisy-pinned-crack-inverse/README.md) by λ:
```
−λ² l_yy = 2(R²E_2²−E_1²) + λ R d_2 l_y − (λ²/2) l_y² − λ d_2 R_y .
```
The rescaled drift λ d_2 is uniformly bounded and Lipschitz in y. We need a sharper local estimate of the l_y terms than a fixed-length Hölder seminorm.

For either single-side impedance z, subtract the two Riccati equations. In the stable direction the difference solves a linear first-order equation with damping rate at least c/λ and source at most Cb/λ; for the right impedance use the reverse x direction. For example the forward damping rate for z_L is (z_(L,1)+z_(L,2))/(λ a_1), and the forcing is `(a_1−a_2)(1+z_(L,2)²/(a_1a_2))/λ`. Integrating its periodic bounded solution from the infinite stable end gives ∥z_1−z_2∥∞≤C b, and the equation bounds the Lipschitz seminorm of z_1−z_2 by Cb/λ. In y the same bounds hold up to fixed factors. Consequently, from λ l_y=−(d_1−R d_2), on an interval of length comparable to r the oscillation of λ l_y is ≤C(b r/λ+r^β). Here the second term is the oscillation of R times bounded d_2; the first controls both d_1−d_2 and (R−1) times the variation of d_2.

Use a quasi-uniform subgrid of step comparable to r≥C_0/n in the resistance coordinate (subset of the original uniform **physical** grid; its transformed lengths are uniformly comparable). The ξ-lengthwise secants of l across its cells give
```
∥λ l_y∥∞ ≤ C(λ δ/r+b r/λ+r^β).
```
From nearby nodes and this secant bound, ∥l∥∞ is at most `C(δ+b(r/λ)²+r^(1+β)/λ)`. We will retain the latter estimate in the absorption argument. Select the maximal R-average cell and the signed neighboring hat exactly as in the deterministic finite-grid proof. Multiplying the earlier comparison by λ makes the hat's source error O(λ² δ/r²), the scaled drift commutator O(r^β), and the terms with λ l_y at most the secant bound above up to a constant (the scaled derivative is uniformly bounded). The local source term errors due to E_1−E_2 are bounded by ∥l∥∞. The same procedure for the swapped pair bounds the opposite ratio, and the maxima for the two ratios are comparable since all a lie between m and M. Combining and retaining the secant estimate for ∥l∥∞ gives
```
b ≤ C(λ² δ/r² + r^β + b r/λ)
```
when r≤λ; here λδ/r is dominated by λ²δ/r² and the terms b(r/λ)² and r^(1+β)/λ are absorbed into the displayed last and middle terms, respectively. Choose r≤cλ with fixed c small enough so the last term is absorbed on the left. Thus in the indirect-resolution regime
```
b≤C(λ² δ/r² + r^β).
```
Taking r comparable to max{1/n,(λ²δ)^(1/(β+2))} works when this is at most a suitably small fixed multiple of λ. If not, either λ is ≤C/n or δ≥c λ^β; in either case the direct probe estimate from §1 gives the claimed uniform upper bound. The argument only estimates data from actual nodes (the hat second derivatives are point masses), and a feasible coefficient estimator exists as before by compactness. At δ=0 use the n term directly. For a full continuum scan let n tend to infinity, or use the continuous mollifier version of the same argument.

## 3. Noise lower bound even when λ may vary over a supplied interval

Use the translated cosine pair of the [noisy inverse theorem](../holder-noisy-pinned-crack-inverse/README.md), amplitude η N^(−β), period 1/N. For every λ with Nλ≥1 the ordered transfer matrix bounds give a sup difference ≤C N^(−(β+2))λ^(−2) with C uniform (higher odd-order terms have uniform factorial bounds for ε=(Nλ)^(-1)≤1). This applies simultaneously to every λ≥λ_min. If δ≤λ_min^β take N a sufficiently large fixed multiple of ((δ λ_min²)^(-1/(β+2))), so Nλ_min≥1 and these scans differ by at most 2δ at **every** available pin and length. A common adversarial transcript then gives an error at least c(δ λ_min²)^(β/(β+2)), irrespective of any adaptive length choices. If δ≥λ_min^β, use two constant weights separated by order δ, with constant scans at all λ; the prior contains such constants for small δ. This proves the two noise scales. At a prescribed single length, the prior [exact adaptive hiding construction](../optimal-finite-pinned-crack-scan/README.md) gives the additional n^(−β) lower bound uniformly in λ: the balancing phase exists at each positive λ and the template's nonsymmetry separation was uniform over all phases. Maxima and sums of finitely many nonnegative rates differ only by constant factors.

## Replay and limits

Run `python3 check.py | cmp - replay.txt`. The replay verifies the algebraic division of the direct and indirect resolution regimes and numerical transfer scaling at several lengths. This gives no engineering procedure for changing a material process-zone length, and does not recover a physically unknown λ jointly with the profile. It compares mathematical observations under a supplied length and registered spatial scan.
