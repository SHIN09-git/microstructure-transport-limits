# The C¹,¹ endpoint: sharp Q⁻³ stacked-material transport stability

Research stage, author self-check. The [smooth stacked-layer theorem](../ct-blurred-stacked-layer-minimax/README.md) gave the exact power for noninteger Hölder orders and left an arbitrarily small power loss at the general C¹,¹ endpoint. This note removes that loss for the same **registered separated graph-stack** of scalar positive phases, of known fixed positive contrast. It does not claim the same theorem for arbitrary non-graph materials with merely a reach bound. All geometry lengths are normalized to the periodic cell.

For uniform C¹,¹ endpoint graphs, an exact horizontal spectral band of radius Q in the vertical indices 0 through p bounds the whole periodic conductivity-tensor ambiguity by C Q⁻³. The [same-view sinusoidal constructions](../ct-blurred-real3d-tensor/README.md) or their extension to a flat stack supply a matching order lower bound. With a fixed known Gaussian blur and adversarial L² noise δ, the corresponding sharp order is (log(1/δ))⁻³/². Constants depend on the prior, layer gaps, and phase values; the sharpness class has room for small flat-stack perturbations. This closes the endpoint for all admissible pairs in this specified class, not just the earlier near-flat one-coordinate conditioning experiment.

## 1. Uniform Zygmund trace at a C¹,¹ graph interface

We prove that the one-sided gradient traces of the affine-periodic cell solution, pulled back to horizontal graph coordinates, have a uniform Zygmund bound:
```
|E(x+t)+E(x−t)−2E(x)| ≤ C |t|     (|e|≤1 for the macroscopic load).
```
In particular this is a second-difference bound; it does **not** assert a bounded tangential derivative of the gradient or a Lipschitz first-difference estimate.

Fix an interface point and locally flatten its graph by the vertical shear. On a chart of radius r₀ bounded below by the geometric prior, it is now z=0, and the energy coefficient A equals a_± times the same uniformly elliptic Lipschitz matrix shape factor on the two sides. In particular each side has a uniform Lipschitz norm. The other interfaces are outside the chart. The total potential u in the flattened variables solves the homogeneous transmission equation. Its gradient is bounded on the smaller chart by the non-endpoint C^{1,α} estimate for any fixed α∈(0,1), using the uniform C¹,¹ prior and the fixed-contrast corrector energy. The precise reference is [Zhuge, Theorem 1.1 and Corollary 3.9](https://arxiv.org/pdf/2008.06797#page=4), with constants depending on the normalized charts, coefficient ellipticity, and Hölder character. We only use that original theorem at noninteger exponents.

At the flattened center freeze the Lipschitz matrices separately on the two sides to get a single flat transmission coefficient A₀. For dyadic radii r≤r₀ solve the homogeneous frozen equation on B_r with boundary values u; call its weak solution v_r. These problems all use the **same** frozen coefficient at this center. Minimality gives ||∇v_r||_{L²,av(B_r)} ≤ C, where avg indicates root mean square. The difference w=u−v_r has zero trace on ∂B_r and satisfies
```
div(A ∇w) = div((A₀−A)∇v_r).
```
Testing with w gives ||∇w||_{L²,av(B_r)}≤Cr since the coefficient oscillation is O(r). Poincaré then gives ||w||_{L²,av(B_r)}≤Cr².

We also need **pointwise** approximation near the center. Scale B_r to unit radius and scale w by 1/r. In the scaled half-balls inside B_{1/2}, ∇v_r is uniformly bounded and uniformly C^α up to the flat interface by the constant-coefficient transmission estimates and the previous energy bound. The scaled A−A₀ is O(r) in the **piecewise** C^α norm, since each matrix is Lipschitz with a fixed constant before scaling. Their product, the scaled divergence data, is consequently O(r) in C^α; the scaled L² norm of w/r is also O(r). Apply the local divergence-form transmission estimate to w on B_{r/2}, yielding
```
||∇u−∇v_r||_{L∞(B_{r/4,+})} +
||∇u−∇v_r||_{L∞(B_{r/4,−})} ≤ C r,
```
including one-sided traces. This step uses the scaled nonzero transmission data as in the cited corollary; it does not require w to have zero conormal jump for that data representation.

For adjacent radii r and r/2, v_r−v_{r/2} solves the **homogeneous same frozen transmission equation** on B_{r/2}. Its average gradient norm there is O(r) by the energy estimates for u−v at both radii. Subtract a common constant, use Poincaré, rescale, and apply the higher-order flat constant-coefficient transmission estimate — e.g. the same cited theorem at k=3. This gives an O(1/r) bound on its third derivatives up to the flat interface on B_{r/4}. In particular its gradient trace has tangential second differences of size at most C |t|²/r when all three points lie in that smaller flat disk.

For a given small t, telescope the v_r from r₀ to the last radius between 16|t| and 32|t|. The coarsest trace is smooth with uniformly bounded second derivative. The sum of the higher-resolution second differences is at most C |t|² sum_r 1/r≤C'|t|. The final pointwise approximation to u at all three points is O(r)=O(|t|). This proves the asserted Zygmund bound at the center. The choice of center was arbitrary and chart constants are uniform; for larger |t| the original gradient bound suffices. None of this reasoning assumes a gradient modulus at the integer endpoint.

The conversion back to physical gradient traces multiplies them by the inverse-transpose derivative of the shear, which is Lipschitz and uniformly bounded. The graph normal is also Lipschitz. Products of bounded Zygmund functions are Zygmund: the second difference product identity contains the two second differences and two products of first differences, and a dyadic summation gives first differences O(s log(e/s)), so the latter terms are O(s² log²(e/s))=O(s). For that first-difference estimate use Δ_h f(x)=(1/2)Δ_{2h} f(x)−(1/2)Δ_h² f(x+h), iterate out to a fixed macroscopic scale, and telescope the second differences. Thus all one-sided physical trace quantities defining the stress
```
B=(a−b)|E_tan|²+(1/b−1/a)j_normal²
```
are uniformly Zygmund in horizontal coordinates. The same reasoning applies at every interface in the finite separated stack.

## 2. Substitute the endpoint trace estimate in the variational shape comparison

Let P_Q be the even smooth-frequency cutoff of the [two-interface calculation](../ct-blurred-two-moving-layer-minimax/README.md), with normalized kernel that is the periodicized rescaling of a Schwartz function. Because its kernel is even, B−P_QB is one half of its integral against the second difference of B. The preceding estimate immediately gives
```
||B−P_QB||∞ ≤ C Q⁻¹
```
using the absolute first moment of the scaled kernel, with no logarithm. This is precisely where using just a first-difference modulus would unnecessarily lose a logarithm.

For clarity the remaining steps of the endpoint comparison are as follows. Measure the p+1 vertical moment fields, which have the [uniform local endpoint inverse](../ct-blurred-stacked-layer-minimax/README.md). Their difference G is uniformly C¹,¹. Exact low-band equality gives P_QG=0 and hence ||G||∞=O(Q⁻²), ||∇G||∞=O(Q⁻¹); the smooth approximation bounds use the Lipschitz gradient and the even kernel, not any fractional reserve. With Gaussian blur use Q a sufficiently small multiple of √log(1/δ); the low-mode terms are again smaller than these powers. Graph displacements are L(x)G+O(|G|²) with L uniformly C¹,¹ by the moment-map inverse. The thin-strip diffeomorphism of width 1/Q has derivative O(Q⁻¹) and induces an O(Q⁻³) remainder after the first variation. The first variation is a sum of pairings ∫±B δh over the interfaces. Its coefficient multiplying G, the product of B and the smooth inverse matrix L(x), is still Zygmund by the product rule. Therefore that pairing is O(Q⁻¹·Q⁻²)=O(Q⁻³) after moving its low-frequency part onto the measured G. The graph-inverse quadratic error is O(Q⁻⁴), smaller. This holds uniformly for all macroscopic loads, hence in the tensor operator norm.

The lower examples have smooth oscillating interfaces of amplitude κm⁻² and uniformly positive reach, identical full low Fourier image below m, and effective tensor difference of order m⁻³ at fixed phase contrast. Their Gaussian image distance is at most C m⁻¹ exp(−c_σ m²). The exact-cutoff and midpoint-noise comparisons therefore match the two upper rates.

## Scope and replay

This endpoint argument uses local frozen-problem comparison and known transmission estimates; it does not attribute a C¹,¹ Schauder theorem to the cited author, nor assert a general geometry reconstruction theorem. Whether the same power holds in different topology classes, without a graph/registration prior, or under different image operators is separate. The replay verifies the scale summation and exact second-difference product algebra: `sha256sum -c SHA256SUMS`, then `python3 check.py | cmp - replay.txt`. It is not an experimental scanner study or an independent review.
