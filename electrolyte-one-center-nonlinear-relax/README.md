# One composition can suffice when relaxation changes the endpoint pairing

Author-checked theory draft; no experiment or independent review.

In the [constant-D, constant-transference result](https://github.com/SHIN09-git/microstructure-transport-limits/tree/ca3e14479fdb2c8d13feabf98997808f681ed3b8/electrolyte-three-composition-inverse), any current history at one fixed uniform mean was exactly blind to odd parts of the concentration-voltage coefficient. Here one composition and two calibrated interruption delays do determine that coefficient if nonlinear salt migration changes the **pairing** of endpoint concentrations. A specific scalar concentrated-electrolyte model has that effect and yields an order-sharp noise bound. It does not identify the resistivity from these open-circuit traces; nor is it a claim about a reported experiment. Background: [operando profile measurements](https://iopscience.iop.org/article/10.1149/1945-7111/acf626) and [concentrated-electrolyte transference characterization](https://iopscience.iop.org/article/10.1149/1945-7111/adca04).

## Endpoint-pair inverse theorem

Fix a mean m and write the two families of actual endpoint pairs as m+a and m−φ_i(a), for small a≥0, independently indexed by the *observed* common upper endpoint m+a, not by the same current. Suppose φ_i are C², strictly increasing with derivative bounded above and below, φ_i(0)=0, and Φ=φ₁∘φ₂⁻¹ obeys
```
0 < y−Φ(y) ≍ y^r,     r>1,
```
uniformly for small positive y. For a Lipschitz function W=G' in a fixed positive class, read
```
D_i(a)=G(m+a)−G(m−φ_i(a)),  0≤a≤A,
```
with independently bounded deterministic absolute error ε (no averaging assumption). Then the two exact families determine W on a fixed two-sided interval around m. The sharp uniform error order there is ε^(1/(r+1)) as ε→0. Interior smaller fixed endpoints are sufficient; no lower bound is asserted outside the sampled local range. The maps in this theorem are known in the observation coordinate. Errors in known endpoint coordinates bounded by η enter the voltage-family stability at O(η) as long as W itself is bounded.

**Upper.** Take two admissible W consistent with the same record, let G be a primitive of their difference, and write F(y)=G(m−y)−G(m). Difference of the two voltage families gives |F(y)−F(Φ(y))|≤4ε. Since Φ(y)<y, its n-fold iterate y_n tends to zero, with y_n≤C n^(−1/(r−1)). To see the uniform constant, the decrement comparable to y^r and the mean value theorem imply y_(j+1)^(1−r)−y_j^(1−r)≥c>0. A single near-mean divided-difference voltage, at a≈sqrt ε, gives |W₁(m)−W₂(m)|≤C sqrt ε using the Lipschitz prior. Consequently
```
|F(y)| ≤ 4n ε + C [sqrt(ε) n^(−1/(r−1)) + n^(−2/(r−1))].
```
Set n comparable to ε^(-(r−1)/(r+1)) to get O(ε^(2/(r+1))). Voltage data transfer the primitive bound to the positive branch. A uniformly Lipschitz derivative then has sup norm controlled by the square root of this uniform primitive bound via one-sided difference quotients, including at m. Exact uniqueness also follows from iterating Φ with exact equal data and continuity at zero. This is an existence bound based on the continuous families, not a finite sampling algorithm.

**Lower.** Put F(y)=d h² ψ(y/h), a fixed smooth bump inside h<y<2h with small fixed d>0, and define G(m+a)−G(m)=F(φ₂(a)). The derivative perturbation is O(h) and bounded below at a negative-side landmark by c h, with uniformly bounded Lipschitz norm (gluing to zero across the mean is exact). Family 2 has zero perturbation. In family 1 the difference is F(y)−F(Φ(y)). If the integration segment intersects the support, y is comparable to h, since Φ(y)≥y/2 locally. Thus the difference is O(h) times O(h^r)=O(h^(r+1)); if it misses, the difference is zero. Opposite perturbations around a positive baseline can share a common noisy record for h proportional to ε^(1/(r+1)), proving the rate.

## Explicit nonlinear cell at one conserved mean

Take normalized spatial interval [−1,1], constant D=1 and effective salt blocking factor q(c)=1+λ(c−m), with fixed λ>0 and positive q within the small probing range. This is a scalar model without volume-change or solvent advection beyond that included in the flux law. The positive oriented current J gives steady zero salt flux
```
c_x=J [1+λ(c−m)],    mean(c)=m.
```
Writing P=λJ, the initial profile is
```
1+λ(c(x,0)−m) = [P/sinh(P)] exp(Px).
```
Switch to J=0 and let the concentration diffuse with homogeneous Neumann ends. Corrected open-circuit bulk voltage at delay τ is the primitive difference of W between the two endpoints, regardless of interior monotonicity. The post-interrupt τ=0+ voltage uses the exact initial endpoint values (the Neumann derivative at the boundary can adjust without an instantaneous change in concentration). Later delay τ=1 in the chosen diffusion units gives the other protocol.

In terms of Neumann heat evolution S_τ, expansion of the initial data and linearity give
```
λ(c(x,τ)−m) = P (S_τ x) + P²[S_τ(x²/2−1/6)] + O(P³).
```
The remainder is uniform by contraction of the semigroup on bounded data. For f=(S_τ x)(1)>0, g=[S_τ(x²/2−1/6)](1), odd/even symmetry gives upper endpoint a=(P f+P²g)/λ+O(P³) and negative-endpoint magnitude (P f−P²g)/λ+O(P³). Inverting the positive branch near P=0 shows
```
φ_τ(a)=a−2λ(g/f²) a²+O(a³).
```
At τ=0, f=1 and g=1/3. For τ>0, the elementary odd sine and even cosine Neumann expansions at x=1 give
```
f=2 Σ_(n≥0) exp[−((n+1/2)π)²τ]/((n+1/2)π)²,
g=2 Σ_(n≥1) exp[−(nπ)²τ]/(nπ)².
```
Hence at τ=1, f≥(8/π²)e^(−π²/4) and g≤(1/3)e^(−π²), so g/f²≤π⁴ e^(−π²/2)/192<1/3. Thus Φ=φ_0∘φ_1⁻¹ has y−Φ(y) asymptotic to a strictly positive constant times y². Both maps are increasing on a common small-amplitude range by their positive linear terms; at each delay prepare the current corresponding to the requested upper endpoint. Apply the theorem with r=2: W is uniquely recoverable at this single fixed mean, with worst uniform error Θ(ε^(1/3)). If λ=0, every pairing is exactly symmetric, and the earlier invisibility returns. At λ→0 the constants need not be bounded. The third-order remainder comes from analytic dependence on P near zero, including after the fixed-time linear semigroup.

This is an open-circuit bulk identity after clearing electrode contributions. It assumes the endpoint pairing curves can be measured or calibrated and does not treat unknown side reactions, multicomponent diffusion, transference-frame conversion, or delayed electronics. The absolute protocol time scales with the actual sample's diffusion time. Neither a journal rank nor experimental confirmation is asserted.

Run `python3 check.py | cmp - replay.txt`. Checks: exact Taylor coefficients, sign-gap estimate and exponent balance. The proofs of the model-specific endpoint shape and the deterministic minimax law are separate.
