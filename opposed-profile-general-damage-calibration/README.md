# Two opposed damage profiles give sharp calibration on an interior overlap

Research note, author checked, not peer reviewed. This is a static, one-dimensional damage-only model with a **known** potential G(u), not elasticity, fracture propagation, or a physical metrology claim. It generalizes the [support-matched AT1 result](../support-matched-at1-profile-calibration/README.md): the two profiles need not share free tips, and can include the AT2 quadratic potential away from a tip or infinity. We require only an interval on which two registered solutions have **opposed, uniformly nonzero slopes** and take values inside a fixed positive interval with G'>0 and G smooth there. In the sharp lower we additionally assume G''≥0 there, as for G(u)=u^p with p≥1. Variational boundaries may be independently prescribed for the two profiles.

In the positive smooth portion, the damage equation with weight a and length λ is
```
(a u')' = (a/(2λ²)) G'(u).
```
Take a uniformly positive bounded β-Hölder class for a, 0<β≤1, λ in a compact positive interval, known profile bounds, and opposed slope margin. The full exact opposed profiles identify λ and the normalized a on their overlap, with no tip measurement and no derivative of a required. Under deterministic sup error δ on each full profile, the optimal worst-case orders in classes admitting an interior homogeneous neighborhood are
```
λ calibration:     δ^(2β/(β+1)),
relative weight:   δ^(β/(β+1))  (sup and L¹).
```
The lower can keep **all four Dirichlet profile values** exactly as at the reference endpoints. An absolute flux measurement can set scale, but the sharp lower here does not additionally impose equality of those fluxes across competing models. If no Dirichlet endpoints are supplied, the same lower follows more simply from fixed initial data.

## 1. Interior weak formula and shape recovery

Let L be increasing and R decreasing, D=L'−R'>0 and F=L'/D∈(0,1). In signed flux variables z_L=λ a L' and z_R=λa R', F=z_L/(z_L−z_R). Consequently F is C¹ even if a is only Hölder. The two equations give, with κ=1/(2λ²),
```
F' = κ B,
B = [(1−F)G'(L)+F G'(R)]/D,
(a D)' = κ a [G'(L)−G'(R)].
```
The first identity follows by differentiating the **flux ratio**, not by assuming classical second derivatives of each profile. Choose a fixed nonnegative smooth φ with positive integral supported in the interior of the overlap. The coefficient is given by the weak formula
```
κ = −∫ φ' F / ∫ φ B.
```
Its denominator has a positive uniform lower bound under the stated field and slope bounds. Integrating the second identity, the shape of a is proportional to
```
D(x)^(-1) exp(κ ∫_(x_0)^x [G'(L)−G'(R)]/D),
```
with the proportionality fixed by the chosen normalization. Multiplying a by a constant cannot be detected from profiles alone. A nonzero signed flux at any given interior position, with the stated normalization, fixes that scale.

## 2. Sharp-order upper in raw profile noise

Compare exact feasible profiles matching the same available curves. Their values differ by at most Cδ; their slopes are uniformly C^β by the flux equation and positive bounds on a. One-sided or ordinary secants yield slope discrepancy O(δ^(β/(β+1))) uniformly. The formula for a's normalized shape then gives the stated weight bound.

For calibration the two integrands in the weak formula are smooth functions of L,R,L',R' on the bounded set with D>0; their uniformly bounded dependence on profile values costs O(δ). Taylor expansion in the slopes has a quadratic remainder O(δ^(2β/(β+1))). Each linear derivative-difference term is ∫ B_0 e', where e is a profile-value difference and B_0 is a compactly supported uniformly C^β coefficient (including the test weight). Mollify B_0 at scale r: the discrepancy costs O(r^β δ^(β/(β+1))) and the mollified term costs O(δ r^(β−1)) by one integration by parts. Take r comparable to δ^(1/(β+1)). It follows that numerator and denominator discrepancies are both O(δ^(2β/(β+1))), hence so is the recovered λ discrepancy. This uses the integration and the given shape prior, not a pointwise estimate of profile curvature. Selecting a feasible exact model is an admissible estimator.

## 3. Matching lower with the same Dirichlet endpoints

For exposition take I=[0,1] (the construction rescales to any fixed interval admitting a strictly positive homogeneous reference with opposite slope margins). Choose constant reference a_0 and λ_0 and opposed smooth positive reference solutions. Set ε=c N^(-β) with small fixed c, t_N(x)=1+ε cos(2π N x), and H_N=mean(1/t_N). Define
```
λ_N=λ_0 sqrt(H_N),       a_N(x)=a_0 sqrt(H_N) t_N(x).
```
These are uniformly Hölder in the given class for small c; λ_N−λ_0≍ε² by the same mean-zero identity as in the [paired AT2 calibration](../paired-at2-calibration-sharp-noise/README.md), and normalized weights differ by order ε. The matched first-order system in (u,z), z=λ a u', is
```
u'=z/(λ a),    z'=(a/(2λ)) G'(u).
```
For the perturbed model the two time-dependent coefficients are the base ones times 1/(H_N t_N) and t_N respectively. Each of those factors has average one over a microscopic period; minus one, each is O(ε) with bounded periodic primitive O(ε/N). Solve first with the same initial value and signed flux as the reference (for the decreasing member one can shoot backwards). Subtract and integrate the systems, evaluating the oscillating-coefficient forcing first along the smooth base solution; integration by parts with the small primitives costs O(ε/N). The remaining state discrepancies obey a uniform Grönwall estimate on the fixed interval, since G is smooth and solutions stay near the reference positive field range. Thus both profile curves and normalized fluxes are O(ε/N) close.

To make the terminal values exactly match, vary each shot's initial flux by O(ε/N), keeping its initial value fixed. The terminal-value derivative with respect to initial flux is bounded below away from zero for all nearby shots: the variation satisfies `U'=Z/(λa), Z'=(a/(2λ))G''(u)U`, with U=0 and Z=1 at the shot origin; hence U≥distance/(λ M) for that oriented shot, after reversing the flux sign for backwards integration. This uses G''≥0 and the reference margin and proves the local inverse/adjustment by the mean value theorem. The adjusted solutions stay O(ε/N) close and keep the opposed slope margin. They are the convex Dirichlet minimizers in the corresponding positive field range; where a global convex extension is not assumed, only their exact model equations are needed. Consequently midpoint noisy curves fit both exact models at error scale ε/N, even with their known endpoint values. Taking N on the scale δ^(-1/(β+1)) with the appropriate constant gives both lower bounds. The nondegenerate class must include these small admissible perturbations; no rate is asserted at a vanishing slope or a vanishing G' margin.

## Replay

Run `python3 check.py | cmp - replay.txt`. It checks the flux-ratio algebra for polynomial potentials using exact fractions, the matched coefficient means, and the rate balances. The opposed-profile lower is analytic and not an experimental or simulated fracture trial.
