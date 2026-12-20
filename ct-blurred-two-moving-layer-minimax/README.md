# Sharp resolution limits for conductivity of two moving periodic interfaces

Research stage, author self-check, not laboratory validation or a journal claim. Fix two positive scalar phase conductivities a>b>0. In T³ the phase a is the periodic interval from a lower graph l(x) to an upper graph u(x), with horizontal x∈T² and ordered real periodic lifts satisfying d₀≤u−l≤1−d₀. Both graphs may move, need not be close to flat, and have C^{k,α} norms uniformly bounded, with integer k≥1, 0<α<1 and β=k+α>1. In this class the worst ambiguity in the **entire effective tensor** from exact band-limited phase images of radius Q is of order Q^{−(2β−1)}. Under fixed Gaussian blur and adversarial L² error δ it is of order (log(1/δ))^{−(β−1/2)}. Constants depend on the prior, contrast and blur. The matching lower statement assumes the norm/separation bounds allow a small perturbation of the half-volume flat slab (as is natural for this class). The lower constructions have uniform positive reach when β>2; the endpoint C¹,¹ is treated separately below. The result is about this registered scalar two-layer class, not arbitrary materials.

The cause of the improved rate is instructive: unresolved shape is O(Q⁻ᵝ) in height, yet it couples in the first variation only to the unresolved part of the interface energy density, which is O(Q^{−(β−1)}). Localizing the deformation to a strip of thickness Q⁻¹ makes the quadratic correction the same order.

## Two vertical observations recover the two registered graph changes

For f(x,z) the phase-a indicator, the vertical modes at frequencies zero and one are pointwise
```
D(x) = u(x)−l(x),
Z(x) = exp(−2π i c(x)) sin(π D(x))/π,    c=(u+l)/2.
```
These identities are exact even if the interval wraps vertically; integrate the periodic Fourier function along the chosen lift. The separation d₀ keeps |Z| bounded below. Between two sufficiently close mode fields, write G=(δD,δZ). The center difference, after a common integer choice of vertical lift, is
```
δc = −Im log(1+δZ/Z)/(2π)
    = −Im(δZ/Z)/(2π) + O(|δZ|²).
```
The lift choice is global: the difference between the continuous local logarithm and the two graph centers is an integer-valued continuous function on a connected torus. This is a change of lift, not a change of the sample. Thus δu and δl are pointwise linear combinations of G with uniformly C^β coefficients determined by the base graph, plus O(|G|²). Their supremum and gradient norms are bounded by C||G||∞ and C(||∇G||∞+||G||∞).

This is why **two** registered vertical modes suffice; thickness alone does not suffice in the two-moving-interface class. Take a flat interval of thickness d and translate it vertically by a nonconstant smooth periodic function of x₁ at each horizontal position, maintaining thickness and separation. The zero vertical mode is identical at all frequencies. The response along x₁ is exactly arithmetic for the flat slab but strictly below arithmetic for the corrugated translate: the functional v↦integral a(x,z) ∂₁v is nonzero, since ∂₁a has noncancelling nonzero sources on two separate graphs. Testing in a neighborhood of one of them shows strict lowering from the zero-corrector energy by minimizing the resulting scalar quadratic. This counterexample concerns thickness, not both vertical modes.

## Readout norms and frequency localization

Choose a real even smooth Fourier cutoff P_Q equal to one near zero and supported on horizontal frequency radius Q/2. It is self-adjoint. For any C^s scalar or vector field V, noninteger s>0,
```
||V−P_Q V||∞ ≤ C_s Q^{−s} ||V||_{C^s}.
```
Indeed periodize the rescaled rapidly decaying Euclidean inverse transform of the cutoff. Its integral is one and all nonzero polynomial moments vanish, because the Fourier cutoff is constant near zero. Taylor expansion of the periodic extension through order floor(s), with Hölder remainder and the finite s-th absolute kernel moment, proves the estimate. The same argument applies to derivatives within their respective Hölder classes. This is an approximation bound for a smooth-frequency projection, not a claim about an unsmoothed truncated Fourier series.

If the full phase images agree for all |(k,k_z)|≤Q, k_z=0,1 at horizontal |k|≤Q/2 are included for Q sufficiently large. Therefore P_Q G=0, and since G has bounded C^β norm, its sup and gradient norms are O(Q⁻ᵝ) and O(Q^{1−β}). If instead the L² difference of fixed Gaussian-blurred full images is ≤η, vertical extraction and the Gaussian multiplier give
```
||P_Q G||₂ ≤ C exp(C_σ Q²) η,
||P_Q G||∞ + Q⁻¹ ||∇P_Q G||∞ ≤ C Q exp(C_σ Q²) η
```
in the two horizontal coordinates by counting modes and Cauchy–Schwarz. Choosing Q a sufficiently small fixed multiple of √log(1/η) makes these observed terms smaller than the polynomial approximation terms. It also ensures G is small for the preceding lift construction. In fact only the two vertical modes in the observed band are needed for the upper theorem, not the rest of the full image.

## Shape expansion with a thin supported comparison

Let a_base denote the two-phase coefficient of the first specimen, and E=e+∇v its total periodic minimizing gradient for a unit macroscopic load e. The local total potential is affine plus a periodic corrector. Across each smooth interface its potential and normal current are continuous. By [Zhuge, Theorem 1.1](https://arxiv.org/pdf/2008.06797#page=4), the potential is piecewise C^{k,α} up to the interface: here each phase coefficient is constant and both transmitted jump data are zero. The estimates are uniform: local charts of bounded graph norm and radii controlled by the prior can isolate the two interfaces (the height gap and slope bounds prevent cross-interface approach on these radii). The affine potential is considered in a local lift and the zero-mean periodic corrector has global H¹ norm bounded by ellipticity, the cell period, and |e|. A finite covering and interior estimates away from the interfaces yield a uniform gradient sup bound and piecewise C^{β−1} traces. In particular this use of the regularity theorem does not assume a globally continuous full gradient.

Take s=1/Q. In separate vertical strips around the two base graphs choose the periodic displacement field
```
V=e_z [δl(x) χ((z−l(x))/s) + δu(x) χ((z−u(x))/s)],
```
with a fixed smooth cutoff χ supported in (−1,1), χ(0)=1, wrapped in z as appropriate. The strips are disjoint for large Q; Φ=I+V is a vertical increasing diffeomorphism carrying the old interfaces to the new ones. From the readout bounds,
```
|supp V| ≤ C/Q,              θ=||DV||∞ ≤ C Q^{1−β}.
```
For every load, the exact pulled-back energy coefficient is a_base det(DΦ)(DΦ)⁻¹(DΦ)⁻ᵀ. Affine-periodic load is preserved because V is periodic. The Taylor remainder after its linearization is O(θ²) on the strips, zero elsewhere. The corrected optimizer differs in gradient from E by at most C θ |supp V|^{1/2}: subtract the two Euler equations and use coercivity and the uniform gradient bound for E. The energy gain from adjusting the corrector is therefore O(θ²|supp V|), by completing the quadratic variation. It follows that
```
eᵀ(K_new−K_base)e
  = integral a_base (|E|² I−2 EEᵀ) : DV
    + O(Q^{−(2β−1)}).
```

Within each phase the displayed stress is divergence-free (constant a_base, curl-free and divergence-free E there). Integrate by parts within each phase; periodic faces cancel, and the limiting traces exist by the regularity above. If n is the unit normal pointing out of phase a, the jump in tangential stress cancels because E_tangent and j_normal are continuous. The scalar normal stress jump is
```
B = (a−b) |E_tangent|² + (1/b−1/a) j_normal² .
```
The surface factor n_z dS equals dx at the upper graph and −dx at the lower graph. Hence the linear term is exactly integral (B_upper δu−B_lower δl) dx. Both trace densities are uniformly C^{β−1} on the horizontal torus for every unit e, with all constants controlled by the stated class. This uses only the scalar fixed contrast, not small background slopes.

Substitute the graph-inversion expansion. The linear term has the form integral C(x)·G(x) dx + O(||G||∞²), with uniformly C^{β−1} coefficient C. The quadratic graph-inversion error is O(Q⁻²ᵝ), smaller than the target. For the important pairing, use self-adjointness:
```
| integral C·G |
 ≤ ||C−P_Q C||∞ ||G||₁ + ||C||₂ ||P_Q G||₂
 ≤ C Q^{−(2β−1)} + C ||P_Q G||₂.
```
The last term is zero under exact Fourier equality and negligible with the above choice of Q under blur noise. This proves the asserted upper bounds uniformly over unit e and hence in matrix operator norm. No claim is made for unknown registration, unknown phase coefficients, extra phases, or a contrast tending to zero with Q.

## Matching lower bounds and endpoints

The [explicit same-view 3D examples](../ct-blurred-real3d-tensor/README.md) use the two frequencies m and 2m in the same horizontal cosine shape, with the same small amplitude. Set that amplitude here to ε_m=κ m⁻ᵝ. The modes are C^β-bounded uniformly, as each derivative contributes at most powers of m and the last Hölder seminorm contributes the fractional power. The direct fixed-contrast expansion in that proof has a leading eigenvalue/tensor difference c m ε_m² and an error O(m² |ε_m|³), smaller since β>1. Its trace difference has nonzero coefficient for a≠b, so the lower bound also applies to this scalar rotational invariant. These two masks are a subset of the present class (one graph fixed). Full phase images agree below m; take m just above Q. For fixed Gaussian blur, their distance is at most C√ε_m exp(−c_σ m²). Choose the smallest m making this at most twice the allowed δ, so m is comparable to √log(1/δ). The midpoint is an admissible noisy image for both, forcing any estimator to err by at least half the coefficient separation on one member. The upper bound applied to every pair of consistent models gives a matching upper bound on the diameter; an estimator can in principle output the tensor of any consistent model. This is an identifiability rate, not a claim of an efficient reconstruction algorithm.

When β>2 the sine examples in this class have uniformly bounded curvature and positive reach. For 1<β<2 the proof holds in the stated Hölder graph class but the particular sharpness examples do not have a uniform reach constraint. At the integer smoothness endpoint C¹,¹, the graph cutoff bounds remain Q⁻² and Q⁻¹ by Lipschitz-gradient Taylor remainder; the stated transmission estimate supplies C^α interface densities for every α<1. The general-pair upper bound is thus O_ε(Q⁻³⁺ᵋ) (or the corresponding logarithmic exponent), with the order Q⁻³ lower bound from the uniformly positive-reach sine pair. Exact removal of this endpoint gap is not asserted for arbitrary pairs. The earlier sharp C¹,¹ result concerns its more restricted near-flat projected-thickness setting.

## Literature and replay

The transmission estimates are the classical regularity input, used here directly with the authors' stated constants ([Zhuge, journal version](https://doi.org/10.1016/j.matpur.2021.07.003)); the cutoff and point-spread data model are standard tools. The new proposed statement is their use in proving a matched **conductivity** ambiguity rate for a registered two-moving-graph class, rather than a shape-reconstruction rate. No priority or journal tier is asserted. The lightweight `python3 check.py | cmp - replay.txt` checks the two-mode inverse and sign and normalization of the flat stress derivatives; the actual rate is the analytic proof. The linked predecessor separately checks a genuinely 3D mesh expansion. Verify files using `sha256sum -c SHA256SUMS`.
