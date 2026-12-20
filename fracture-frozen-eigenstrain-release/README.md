# Frozen-eigenstrain crack release is identifiable even when the conventional contour is not

Research draft, author checked; not independently reviewed or experimentally validated.

The [elastic-strain contour counterexamples](https://github.com/SHIN09-git/microstructure-transport-limits/tree/bacfdc40a2bce6c28b5b90d7d18f0f6bc1b78d36/fracture-plane-isochoric-j) alter the conventional elastic-energy/total-displacement J expression with no change to the stress. Here we separate that expression from the actual energy reduction for a prescribed traction-free extension when eigenstrain is **frozen in the spatial frame** during the virtual advance. This uses the linear superposition behind [Bueckner's crack-face loading principle](https://trid.trb.org/view/3976); it is consistent with [Lei–O'Dowd–Webster's need for a different residual-stress contour expression](https://doi.org/10.1023/A:1026574400858). The point is an inverse conclusion and its error law, not a proposal that any conventional J be used in a residually stressed plastic process.

## Exact relaxation operator from current stress alone

Fix linear uniformly positive elasticity C, known boundary loading, one old crack and one prescribed extension (zero area/volume removed); use fixed exterior constraints, no body-force changes or new surface work in this calculation, and a nested family of admissible displacement spaces. Elastic eigenstrain p is unchanged when the crack advances. Let u₀ be the current minimizer under the old crack, σ₀=C(e(u₀)−p), and let V_h be the homogeneous increment space for the extended crack. Denote by D_h the bulk-plus-load potential drop, excluding new surface toughness. Direct quadratic expansion around u₀ on the extended space gives
```
D_h = sup_(v∈V_h) [ ℓ_h(v) − (1/2) a_h(v,v) ],
a_h(v,v)=∫ e(v):C e(v),
ℓ_h(v)= (fixed load functional)(v) − ∫ σ₀:e(v).
```
The old displacement is admissible in the relaxed space. Its energy doesn't change merely by adding a zero-volume cut before relaxation, and the quadratic term has no p. A choice of coefficient scale/rigid kernel making a_h a Hilbert norm or quotient is assumed; the residual functional annihilates the usual load-compatible rigid modes. With smooth current stress and well-defined traces, equilibrium rewrites ℓ_h as minus the old traction applied to the new jump with a consistent chosen face sign. No separate measurement of compatible or incompatible eigenstrain is needed. Riesz representation gives D_h=(1/2)||ℓ_h||_(a_h*)²; equivalently this is one auxiliary linear elastic solve on the advanced geometry with release tractions.

In particular any two equal current elastic stresses give equal D_h at every common prescribed advance, regardless of the unobserved eigenstrain decomposition. A globally compatible frozen change p→p+e(w) with w zero on exterior displacement and load boundaries also gives exactly the same entire energy functional under the change of variables u→u+w on each extended domain. This is the situation of the explicit contour counterexamples: in the frozen model their physical elastic relaxation is **identical** even though their unmodified J changes. If p relaxes, redistributes, reorients, or is replaced after advance, the expansion above omits process work and the claim does not apply.

The same formula gives a robust companion:
```
|sqrt(2 D_h(σ₁))−sqrt(2 D_h(σ₂))|
 ≤ ||C^(−1/2)(σ₁−σ₂)||₂ .
```
Indeed the difference of residual functionals is the stress error applied to e(v); apply Cauchy–Schwarz and reverse triangle in the dual Hilbert norm. Identical current outer loads are assumed. This no-derivative stability for finite extension does not require evaluating a noisy traction trace on the crack. A competing prescribed geometry is simply evaluated with its own V_h, not through a local contour proxy.

## Sharp stress-noise law for near-tip release with an advance modulus

For one prescribed straight extension, suppose the limiting G exists, remains uniformly bounded, and |D_h/h−G|≤C₀ h^η for all sufficiently small h, with fixed η>0. Suppose current stress is observed with deterministic energy-L² error at most δ and moduli and geometry known. Then G can be recovered to order
```
δ^(η/(η+1/2)).
```
Use the finite advance formula at h comparable to δ^(1/(η+1/2)): sqrt(D_h/h) has uncertainty O(δ/sqrt h), and the estimate plus bounded G allow conversion of its square with that order. Add O(h^η) for the modulus error. Exact feasible-set diameter is enough; no discrete solver cost is claimed.

**A matching ideal scale-free antiplane example.** Use the full-plane straight Mode III slit, homogeneous μ, old singular field u_ref=A sqrt(r) sin(θ/2), A≠0. Its reference advance functional is defined through the traction on [0,h], not by subtracting infinite absolute energies. In the homogeneous gradient-energy increment space on the extended slit its dual norm is finite: on a bounded connected patch including the extension, the trace jump is controlled by local H¹ modulo common constants via the two crack-side patches connected beyond the new tip, and x^(-1/2) belongs to L^p on a finite extension for p<2 while the H^(1/2) interval trace lies in each finite L^q. Nonzero trial jumps give a positive drop. Scale x by h and v by sqrt h; both terms in the incremental energy scale by h, giving D_ref(h)=G_ref h exactly. This ideal local model is not a finite specimen's far-field calibration.

Take stream potential ψ=μ A sqrt(r) cos(θ/2), whose rotated gradient is the reference shear stress. Add the equilibrium perturbation
```
σ_b−σ_ref = b R_(+π/2) grad[χ(r/H) ψ],
```
where χ=1 for r≤H/2, zero for r≥H, H small and b proportional to H^η. It is traction-free on the old faces since the potential vanishes there, compactly supported, and of energy-L² size O(b sqrt H). This variant can be realized in the frozen-eigenstrain class by keeping the reference total displacement and subtracting the elastic compliance of the stress perturbation from its p; its current equilibrium still holds. Do not assume the same p law applies in an atomistic crack simulation.

For h≤H/2 the current extension traction is exactly (1+b) times the reference, so D_b(h)=(1+b)²G_ref h for those advances. Thus limits differ by order b. For h≥H/2 the preceding dual norm bound gives |sqrt(D_b(h)/h)−sqrt(G_ref)|≤C b sqrt(H/h), so |D_b(h)/h−G_b|≤C' b≤C'' h^η. Both states obey the same advance-modulus prior with a suitable fixed small amplitude. Choosing H so stress difference is of order δ yields the claimed sharp lower exponent on this scale-free class even with the entire stress field. This example does not assert sharpness for every finite specimen, or estimates for its unknown modulus exponent.

Run `python3 check.py | cmp - replay.txt` for exact finite-dimensional dual-energy and square-root metric arithmetic; it is not a fracture PDE solver. All claims concern an ideal frozen-eigenstrain linear relaxation, not evolving plasticity, toughness or a real crack-growth prediction.
