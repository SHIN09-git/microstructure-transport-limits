# Plane Mode I/II contour ambiguity persists under isochoric eigenstrain

Research draft, author checked; no independent review or experiment.

The [Mode III threshold](https://github.com/SHIN09-git/microstructure-transport-limits/tree/6c93fbacde6ca7f19004ab4b6f401d2c70642c57/fracture-elastic-strain-j-threshold) distinguishes elastic strain from the conventional mixed energy/displacement contour. We extend the counterexample to in-plane opening and in-plane shear, with **trace-free** compatible eigenstrain and exactly unchanged displacement on the crack faces and exterior. We strengthen the borderline estimate to an assumption on the symmetric eigenstrain difference alone, without assuming control of a total displacement gradient in the same space. This speaks to the displacement-data distinction in [Koko et al., Acta Materialia](https://doi.org/10.1016/j.actamat.2025.121818); it is not a failure claim about their reconstruction assumptions or about a physically modified residual-stress J such as [Lei–O'Dowd–Webster](https://doi.org/10.1023/A:1026574400858).

## Plane equilibrium and a pair of explicit isochoric witnesses

Use homogeneous isotropic plane strain in a slit disk, with θ∈(−π,π), crack faces θ=±π, and no body force. Write σ=C ε_e, ε_e=e(u)−ε*, elastic energy W=(1/2)σ:ε_e, and the conventional unmodified expression
```
J_u(r)=∫_(Γ_r) [ W n_x − (σn)·∂_x u ] ds.
```
The stress can be the usual nonzero singular square-root Mode I or II field. A convenient unnormalized Airy representation is Φ=r^(3/2)P(θ), with σ obtained by rotating its Hessian twice. Use angular parts
```
P_I=cos(θ/2)+cos(3θ/2)/3,    P_II=sin(θ/2)+sin(3θ/2).
```
These functions give biharmonic Airy solutions, with P=P'=0 at the two faces. Normalize their coefficients by arbitrary amplitudes a_I,a_II, not by a fixed conventional K value. In the homogeneous slit these stresses have compatible elastic displacements with eigenstrain zero (biharmonic Airy formulation and simply connected slit), and face traction vanishes.

Let R be rotation by +π/2, and change the total displacement by w=R grad ψ, where ψ=B χ(r) r^(3/2) f(θ), and χ is a smooth radial cutoff equal to one near the tip and zero near the outer boundary. Add e(w) to the eigenstrain. Then σ, ε_e, W, and face traction are exactly unchanged; also div w=0, so the change is trace-free including its plane-strain extension. Choosing f=f'=0 at both faces makes **all** face displacements unchanged, including the opening/sliding jump; exterior displacements unchanged follow from χ. The change is compatible, so no distributional incompatibility in the slit is added. It is a static constitutive gauge unless a history or constitutive slip constraint is separately imposed.

The following explicit choices change J on every sufficiently small circle:
```
f_s = sin(3θ/2)+sin(5θ/2):
  J_{u+w}−J_u = −π a_I B/4       (mixed-in Mode II contributes zero),
f_c = cos(3θ/2)+(3/5)cos(5θ/2):
  J_{u+w}−J_u = +21π a_II B/20  (mixed-in Mode I contributes zero).
```
Both choices have zero f and f' on the faces. Thus any nonzero combination of Modes I and II has a trace-free compatible variation changing the conventional tip contour while preserving these entire readouts. The exact angular calculation below fixes signs for the given R. In these witnesses e(w) is O(r^(-1/2)), is in volume L^p for p<4 and weak L⁴, and is not strong L⁴. In particular the counterexample does not require a dilatational transformation or altering the crack opening displacement.

**Angular verification.** For any r^(3/2)g(θ) the polar Hessian coefficients after removing r^(-1/2) are (3g/4,g'/2,g''+3g/2) in rr,rθ,θθ order. The Airy circular traction is T_r=P''+3P/2, T_θ=−P'/2, normalized by r^(-1/2). Since ∂_x w=R Hess ψ e_x, the shift is minus B times the integral of
```
(P''+3P/2)[−f' cosθ/2+(f''+3f/2)sinθ]
 − (P'/2)[3f cosθ/4−f' sinθ/2].
```
It has constant Fourier coefficients 1/8 for (P_I,f_s) and −21/40 for (P_II,f_c); cross contributions vanish by parity. The included rational trigonometric checker derives these constants and verifies face conditions. No elastic modulus appears in the computed shift when a_I,a_II normalize the stress Airy field itself.

## Strong L⁴ on the symmetric eigenstrain difference is enough for the near-tip limit

Let two fields in the same homogeneous crack setup have identical elastic strain and stress, with |σ|≤C r^(-1/2), body-force-free equilibrium, and traction-free faces. Assume w is locally W¹,p on annular sectors, and only **e(w)** is in strong L^p near the tip for p≥4. Equal elastic strain makes e(w) exactly the difference of physical eigenstrains. Then
```
(1/r)∫_r^(2r) |J_{u+w}(s)−J_u(s)|ds
 ≤ C r^(1/2−2/p) ||e(w)||_(L^p({r<|x|<2r})) → 0.
```
In particular if both unmodified contours possess small-radius limits, the limits agree. This does not assert existence of a path-independent limit for arbitrary distributed eigenstrain.

To see the estimate without assuming a global Korn inequality across the cut, cover the annulus by two overlapping Lipschitz sectors, for example θ∈(−π,π/4) and θ∈(−π/4,π). On each, the first Korn estimate for the gradient modulo a constant skew matrix has a uniform constant after dilation. Compare the two constant skews on the fixed-proportion overlap; subtract one skew T on the whole shell to get ||∇w−T||_(L^p)≤C||e(w)||_(L^p). Such a T gives zero contour contribution on every a.e. admissible circle: its first column is a constant vector, and the net traction on the circle is zero by force balance, traction-free faces and the O(r^(1/2)) force bound as the inner circle shrinks. Thus the stress-weighted derivative may use ∇w−T. Fubini in radius and Hölder give the displayed exponent; at p=4 strong integrability on shrinking shells is enough. The explicit witnesses show the endpoint cannot be weakened to weak L⁴ or merely p<4 even with isochoric compatible eigenstrain and matched face displacements. This statement concerns homogeneous plane crack geometry and a known stress exponent; heterogeneous corner singularities can have different powers.

## Derivative-free moments in known pure singular fields

For any fixed singular traction σn=r^(-1/2)T(θ) from the above modes, set a(θ)=T(θ)cosθ, b(θ)=∂_θ[T(θ)sinθ], and G_c(r)=∫ c(θ)·w(r,θ)/sqrt(r) dθ. Angular integration by parts gives
```
J_{u+w}−J_u = −[ r G_a'(r) + G_a(r)/2 + G_b(r) ].
```
Consequently a log-radius average needs one combined interior displacement moment and an endpoint difference, as in the [antiplane counterpart](https://github.com/SHIN09-git/microstructure-transport-limits/tree/7a50127afbbd6342658b7b3e445079fbe1e22ad4/fracture-displacement-moment-readout). This only removes direct numerical differentiation of the displacement trace at a known stress reference. It is not an error model for measuring actual elastic tractions.

Run `python3 check.py | cmp - replay.txt` with SymPy for exact Airy angular coefficients and face conditions. The assumptions are ideal small-strain elasticity and free static compatible eigenstrain, not a constitutive fracture evolution or a journal-level validation.
