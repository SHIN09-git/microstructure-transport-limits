# Thermal-depth gauge of finite anisotropic stacks, and a way to fix it with calibrated volume heating

Research draft, author checked; not independently reviewed or experimentally validated.

[Wang and Ban, §§II.4–5](https://arxiv.org/html/2609.13536v1) give layerwise Schur equivalence and the same-face shear loss for uniform rear admittance. [Krapez on graded thermal quadrupoles](https://www.sciencedirect.com/science/article/pii/S1290072918313292) uses a Liouville coordinate and effusivity; [Ramm on a piecewise-constant heat coefficient](https://www.math.ksu.edu/~ramm/papers/544g.pdf) gives a related one-dimensional inverse result with fewer unknown properties. Here positive heat capacity, physical interface depth, complete reduced in-plane tensor, and cross-plane shear are all unknown. The claims are exact algebraic layer stripping in their natural coordinate and gauge breaking by controlled source profiles, not priority for thermal depth, the transfer matrix, or spectral observability.

## Model and data

A laterally periodic slab has known physical thickness L and finitely many layers of constant C>0 and SPD K. Write a=Kzz, b=Kparallel,z, S=Kparallel−bbᵀ/a. The number and physical depths of layers are unknown. Interfaces have unknown finite contact resistance R≥0; at each interface the conormal heat flux is continuous and the temperature drop in the positive z direction is R times that flux. Rear Robin coefficient H≥0 is spatially uniform and known. Front real-Laplace signals are calibrated in amplitude, signed Fourier mode, and registration. Each exact response curve need only be known on a nonempty open interval, by analytic continuation; constructive limiting arguments below use the exact curve, not a noisy extrapolation prescription.

Define t(z)=∫₀ᶻ sqrt(C/a) dz, β(t)=sqrt(aC), M(t)=S/C, and B(z)=∫₀ᶻ b/a dz. Remove shear by x=ξ+B(z), then pass to t. The transformed equation for a spatial mode k, real Laplace s>0, and no volume source is
```
−(β u_t)_t + β [s+kᵀMk]u = 0,     q=−β u_t.
```
The rear H and all interface jumps q and [u] are unchanged. In particular all front surface-source data factor through t(L), β(t), M(t), and positive R at points in t. The shear profile B and the map z(t) have disappeared.

## Exact converse and layer stripping

Three front flux-to-temperature response curves for k=e₁,e₂,e₁+e₂ determine the full reduced invariants. Start with one k. A maximal visible layer has thermal thickness τ>0, λ=kᵀMk, characteristic admittance y=βsqrt(s+λ). Layers with identical (β,λ) separated by R=0 are merged for this mode. Let Y be measured admittance at its top, and Y_load its bottom load. Direct ODE transfer gives
```
(y−Y)/(y+Y) = exp[−2τsqrt(s+λ)] (y−Y_load)/(y+Y_load).
```
A terminating rear contact gives Y_load=H. An internal contact gives Y_load=(R+1/Y_next)⁻¹, with Y_next the admittance of the remaining stack. These are positive for s>0 except a terminal H=0. The absolute reflected coefficient on the right is at most 1. The two leading algebraic terms of Y at large s therefore determine β and λ:
```
β = lim Y/sqrt(s),  λ = lim 2sqrt(s)[Y/β−sqrt(s)].
```
The remaining factor on the right tends to 1 at a terminal boundary or R>0; tends to nonzero constant when R=0 and adjacent β differ; or is asymptotic to a nonzero constant times 1/s when β agrees but λ differs. The latter follow by expanding the next characteristic admittance, with exponentially small correction through its positive thickness. Thus the logarithm of the absolute measured reflection divided by −2sqrt(s) tends to τ. At isolated zeros one may ignore that argument, and the displayed leading behavior is eventually nonzero. Divide out the propagation, invert the rational formula for Y_load, and stop if Y_load≡H. An interior Y_load cannot be constant because Y_next' >0: at unit entrance temperature the variational energy derivative in s is the strictly positive integral of β|u|², with the positive interface energy (temperature jump)²/R for R>0 and continuity for R=0. Thus an internal stack is not accidentally mistaken for a known terminal contact. At an internal boundary R=lim 1/Y_load; subtract R from 1/Y_load and reciprocate to continue. In particular an interface between identical visible properties still appears if its resistance is positive.

Repeat to obtain the full piecewise stack in t for each mode. The coordinates agree across measurements because τ=l sqrt(C/a) is independent of k. On the common union partition, the recorded λ for the three fixed k recovers M by polarization, β agrees among all, and every nonzero R is seen in every mode. Extra cuts with identical reduced data are merely subdivisions. Thus apart from these trivial subdivisions there is no further gauge in the stated class: same front surface-source curves if and only if the listed reduced invariants agree, regardless of unknown B and z(t). This class can contain physically different stacks even if total physical thickness is known. For instance, any increasing piecewise linear z(t) mapping 0,T to 0,L gives a=β z', C=β/z', S=C M as above, with arbitrary piecewise constant shear b; the family preserves total areal heat capacity ∫β dt, which therefore is not a second independent depth calibration.

## Fixing the gauge with three additional deposition curves

Switch off the front flux and in separate runs deposit a known volumetric profile A(z)>0 on [0,L] times the spatial modes k=0,e₁,e₂. Known A bounded above and strictly below is sufficient; its registration in physical depth must not change with the unknown sample. An arbitrary known periodic uniform-plus-cosine profile can be separated into calibrated Fourier readings. The transformed right-hand side is
```
f_k(t)=A(z(t)) z'(t) exp[i k·B(z(t))].
```
The reduced operator and boundary/interface coefficients are already known from the surface curves. For each k its closed, real, positive quadratic form on L²(β dt) has piecewise H¹ form domain with contact penalties (or continuity when R=0), homogeneous Neumann front and known Robin rear. Because the stack is finite with finite R and positive β, the resolvent is compact. Every eigenfunction φ_j has a nonzero front value: homogeneous Neumann condition plus vanishing value would make its initial state zero; ODE uniqueness and each interface law propagate zero across the entire slab. The same initial-state argument gives simple eigenvalues. The front resolvent trace of f_k has isolated poles at −λ_j with residues φ_j(0) ⟨f_k/β,φ_j⟩_(βdt). To justify even if individual readings cancel poles, expand the Hilbert-space resolvent or use its spectral projection at each pole and the bounded front trace on the form domain. The difference of two sources with identical readings has all residues zero, including poles canceled in both; completeness gives exact f_k. The recoverability uses exact cuts and shape priors, not the conditioning of the meromorphic continuation.

The first source gives the calibrated coordinate by
```
∫₀ᵗ f_0(u)du = ∫₀ᶻ⁽ᵗ⁾ A(v)dv.
```
Positivity of A makes it a unique increasing inverse. Then a=β z', C=β/z', S=C M. Other two f_k/f_0 and the continuous phase based at B(0)=0 determine B(z), hence b=a B'(z). In particular interfaces with only thermal-coordinate or shear variation, invisible under surface readout alone, need not remain invisible. If optical penetration profile A is unknown, the argument for physical depth fails; if A vanishes throughout a region the positive-coordinate inverse fails there. Uniform rear resistance, signed readings, known source amplitude and shape, finite stratification, and lateral periodicity are hypotheses, not instrument settings automatically satisfied by a device.

Run `python3 check.py | cmp - replay.txt`. Checks are transfer identities and a rational depth-gauge example, not a numerical implementation of spectral inversion. This does not give stable recovery for arbitrary graded coefficients (see the [bandwidth law in a simpler constant-reduced half-space](https://github.com/SHIN09-git/microstructure-transport-limits/tree/6ca5d4a5b558f41c2fdff3ca81d8cf4173e3eece/thermal-shear-harmonic-bandwidth)), real data, or a claim of journal rank.
