# Recovering a thermal shear from one optical face and a patterned rear contact

Research draft; author checked, not peer reviewed or experimentally validated.

Wang and Ban [§II.4 and Supplement S5](https://arxiv.org/html/2609.13536v1) show that ideal single-face thermoreflectance with a spatially uniform rear boundary cannot see the two cross-plane shear components of an unconstrained anisotropic Fourier tensor. They discuss separate crystal faces or measuring internal displacement. Here the only temperature/heat source and detector are still on the front; the *known rear contact condition is changed*. This is a different boundary experiment, not a contradiction, and requires rear access for preparation.

## Model and exact statement

A laterally periodic slab has thickness L, known constant heat capacity C>0 and homogeneous SPD thermal conductivity K. In front coordinates write K=(S+b bᵀ/a,b;bᵀ,a), with a>0 and SPD two-by-two S. The square lateral torus has periods P₁,P₂, frequencies k_j=2πj/P (componentwise) and Fourier coefficients defined with exp(−i k_j·x). The front has calibrated normal heat-flux drive and signed, spatially registered temperature readout. Use one real Laplace parameter s>0 (zero initial temperature). A solvable ideal Laplace readout is not an assertion about an FDTR phase-only instrument. Use the true conormal flux. The rear law is outgoing conormal heat flux h(x) times temperature; it may be switched between a known uniform H>0 and the known static pattern h(x)=H−δ[cos(k_e1·x)+cos(k_e2·x)], where 0<2δ<H. Infinite transverse periodic tiling is an idealization, not a finite-edge model.

Four scalar gains with uniform rear contact and two complex spatial harmonics with patterned rear contact, from a uniform front drive in the latter measurement, determine all of K, up to the explicit global period ambiguity in b described below. A prior |L b_i/a|<P_i/2 selects the exact unique representative.

## Shear normalization and transfer

Set B(z)=zb/a, and physical temperature T(x,z)=u(x−B(z),z). The volume-preserving map cancels the cross terms: u solves C∂_t u=∂_z(a∂_z u)+div_x(S grad_x u). In these variables the physical conormal is −a u_z, evaluated at x−B(z). The front coordinates and prescribed flux are unchanged. At the rear, the contact law becomes h(x+B(L)) in u coordinates. This identity also follows directly by expanding the constant-coefficient PDE and its conormal.

Put γ_j=sqrt[(sC+k_jᵀS k_j)/a], D_j=aγ_j tanh(γ_jL), t_j=sech(γ_jL), and R_j=tanh(γ_jL)/(aγ_j). For transformed rear temperature v and front drive g the scalar ODE gives
- front temperature coefficient U_j=R_j g_j+t_j v_j;
- outgoing rear flux coefficient t_j g_j−D_j v_j.

Thus uniform H gives gain Z_j=R_j+t_j²/(D_j+H). First take j=0 to determine a: at s>0 and fixed C,H its strict monotonic decrease in a follows by differentiating the weak equation for unit Neumann drive, giving −∫|u_z|²<0. A constant u would contradict unit front flux. With a fixed, each Z_j strictly decreases in m=sC+k_jᵀ S k_j by derivative −∫|u|²<0. Thus j=e₁,e₂,e₁+e₂ give the three independent entries of S. These one-variable inversions are stable on any fixed compact positive parameter set by continuity and the strict derivative signs. Real cosine gains suffice in this calibration.

## The two extra coefficients are unaliased shifts with explicit signal floor

For the centered reduced contact use g_j=g₀ 1_{j=0}, g₀>0, and put M_j=D_j+H. If A is nearest-neighbor lattice adjacency with edges in the ±e₁,±e₂ directions, then rear v=(M−δA/2)⁻¹t₀g₀e₀. Because ||M⁻¹ δA/2||≤2δ/H<1 on ℓ², the inverse has convergent Neumann series, every summand entry is nonnegative, and a single step yields
```
t_ei v_ei >= δ t_ei t_0 g_0/[2 M_ei M_0] = A_i > 0,   i=1,2.
```
In particular the response is positive real before shifting, independent of any numerical deconvolution. For shifted contact h(x+B(L)), translation conjugates the entire centered rear equation, since D and t are Fourier multipliers and g is constant. It shifts the full front map's uniform-drive output in the same way. Therefore U_ei/|U_ei|=exp(i (2π/P_i) B_i(L)) exactly, even for finite δ. This gives B mod the two periods, and b=a B/L. Conversely shifts by period vectors act trivially on the entire front map with either rear contact, not merely these six readouts. If h and its laboratory registration are unknown, displacement can be confused with a translation of h; the theorem excludes this confounder.

If each measured complex U_ei has absolute error ε<A_i, its circular-phase error is at most arcsin(ε/A_i), by the tangent to a disk centered at a positive real amplitude. A strict prior margin from half-period of more than P_i/(2π) times that bound permits ordinary unwrapping. The t factors can be exponentially small with depth, spatial frequency, or s; global injectivity offers no guarantee of practical sensitivity. This is one reason to use a flat rear reference and a sufficiently long design wavelength. A single-axis pattern leaves the other shear exactly invisible to the full front map because the rear law has continuous translation symmetry in that direction.

## What remains hidden in layered specimens

With a(z),S(z),b(z),C(z) depth-dependent and positive, B(z)=∫₀ᶻ b(ζ)/a(ζ)dζ gives the same change of variables in weak form (preserves volume; the front is fixed). Any number of registered patterns solely at the rear can see at most B(L) when reduced coefficients are fixed; all shear profiles with the same integral give identical front operators. For instance, b(z)/a(z)=(u+v) on the first half and (u−v) on the second has the same front response as constant u for every rear contact, for any v, if each K's in-plane block is completed with the same S. The result therefore recovers a constant shear or its total shift, not a depth profile. Positive, depth-registered markers would be additional experiments, and their influence cannot be assumed observable without suitable transmission.

## Reproduction and limits

Run `python3 check.py | cmp - replay.txt`. The first checks verify signs, shift and a lower bound on mode amplitude in an exact rational Fourier finite section. A separate positive-real-s slab ODE evaluation checks the two response equations and phase extraction in floating point. Neither numerical check is the infinite-operator proof; the Neumann estimate and translation identity establish that above. Known heat capacity, known contact law and signed response are essential hypotheses here. Rear modifications may change the physics or violate pure Robin contact in actual stacks. No claim of priority, experiment, or journal ranking.
