# Asymmetric slab surface exchange from two mass tails and one face split

Author self-check; a linear Robin-model design, not an experimental claim. Extends [the equal-face two-thickness result](../robin-two-thickness-tail/README.md) motivated by [conductivity-relaxation thickness experiments](https://www.sciencedirect.com/science/article/pii/S016727382100014X) and [orientation-dependent surface exchange measurements](https://www.sciencedirect.com/science/article/pii/S0167273811002633). These latter works do not establish that separately prepared faces/plates share the parameters required here.

## Model and measurement sufficiency

On [0,L] take u_t=D u_xx, with u_x(0)=h_-u(0) and −u_x(L)=h_+u(L), all D,h_-,h_+ positive. Distinguish the two faces, and assume both exchange ratios and D are reproduced on two different lengths L and mL (m>1). Unknown initial concentrations may differ and are nonnegative nonzero. Then the two asymptotic mass slopes r₁,r₂ and the single ratio of right to left outgoing flux at late times on the **first** plate identify all three D,h_-,h_+ with their face labels. This uses simultaneous face fluxes with calibrated relative gains, not the total flux alone. The physical coefficients are D h_±. A one-length unknown-loading experiment with perfect left and right flux curves as well as mass still need not identify the parameters.

## Exact derivation and uniqueness

Write k for the lowest positive wavenumber, r(L)=D k², θ_±=arctan(h_±/k) in (0,π/2). The strictly positive ground state is a cosine between the two endpoints with a maximum inside the slab; the phase relation is
    kL=θ_-+θ_+.
For example, φ(x)=cos(kx−θ_-) has the required left boundary slope; at the right it must have phase θ_+. This positive eigenfunction is the ground state by ordinary Sturm–Liouville theory, and positivity of the unknown loading makes its projection nonzero. The tail outgoing flux ratio on length L is
    R=h_+ cos(θ_+)/[h_- cos(θ_−)] = sin(θ_+)/sin(θ_−).
Each coefficient has the same common unknown projection, which cancels.

Let κ=√(r₁/r₂)=k₁/k₂>1 (the ground root strictly decreases as L increases by the phase equation). Set s=k₁L. For a proposed s, the first pair of angles is uniquely given by
    tan θ_- = sin s/(R+cos s),   tan θ_+ = R sin s/(1+R cos s),
on the physical interval 0<s<s_max=arccos[−min(R,1/R)], where both denominators stay positive. This follows by solving sin(s−θ_-)=R sin θ_- on the positive branch. In the second plate each angle is f_κ(θ)=arctan(κ tan θ); thus we must solve
    G(s):=[f_κ(θ_-(s))+f_κ(θ_+(s))]/s = m/κ.
The function G is strictly decreasing. Indeed f_κ is increasing and strictly concave on (0,π/2), since f'_κ=κ/(cos²θ+κ²sin²θ) strictly decreases, so f_κ(θ)/θ strictly decreases. Both θ_± strictly increase with s: their derivatives are (1+R cos s)/(1+2R cos s+R²) and (R²+R cos s)/(same), which are positive on the physical interval. If R>1 the larger θ_+ also has increasing weight θ_+/s, because θ_+'−θ_-'=(R²−1)/(1+2R cos s+R²) is strictly increasing and θ_+−θ_-=0 at s=0. The same reasoning holds with faces swapped for R<1, and equal weights for R=1. Hence as s rises, both values in the weighted average of f_κ(θ)/θ decrease, and the larger weight goes toward the smaller ratio. This proves the claim and gives a one-dimensional inverse by bracket selection. Set k₁=s/L, h_±=k₁ tan θ_±, and D=r₁/k₁². The finite interior inverse is locally Lipschitz at each admissible data point, by the strictly negative derivative and smooth formulas.

Consistency: the upper endpoint of G is κ as s→0. The lower endpoint is 1 for R=1; for R≠1 it is
    [π/2+f_κ(η)]/[π/2+η],   η=arcsin(min(R,1/R)).
Require m/κ strictly between these values. This imposes a stronger check than the symmetric thickness range alone. Without the labeled face ratio any mass-only experiment is invariant under simultaneous reflection of the unknown loading and exchange faces, so at least the face labels are unidentifiable.

## Exact full one-length counterexample
Fix any mass exponent r>0 and face ratio R>0. Run the above first-plate formulas for any s in its open physical interval; use D=rL²/s² so the mass exponent is r. For each choice prepare its own strictly positive ground state, normalized to the same total mass. Then the entire mass curve is e^(−rt) and the two flux traces are fixed proportions 1/(1+R), R/(1+R) of r e^(−rt). Thus one plate cannot always separate even experimentally distinguished faces if the unknown loading may vary. With controlled known uniform loading, separately measured initial fluxes constrain D h_± directly, which is a different experiment.

## Reproduce
python3 check.py. The script checks trigonometric reparameterization, strict sampled monotonicity and recovery of one synthetic asymmetric example. This numerical illustration is not the proof or a measurement.
