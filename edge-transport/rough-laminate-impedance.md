# Exact flat-layer impedances and a bias for independent balanced bumps

Research draft. In the flat periodic two-phase slab model with
high fraction p, one interface is perturbed by any sufficiently
small-slope smooth mean-zero graph u(y), with the other flat
and separated. Phase weights are 1 and eta∈(0,1). This note
gives the explicit finite-wavelength reference response underlying
the high-frequency roughness theorem. It also shows a
systematic conductivity bias for arbitrary independent sign choices
of many balanced local perturbations, not just a periodic ripple.
There is no physical manufacturing distribution in the proof.

Let q=|k|>0 for a nonzero tangential Fourier wavevector
k∈2pi Z^{d-1}. Define for b>0

    C_b(q)=coth(qp)+b coth(q(1-p)),
    S_b(q)=csch(qp)+b csch(q(1-p)),
    D_b(q)=C_b(q)-S_b(q)^2/C_b(q).

Let A=p+(1-p)eta, H=(p+(1-p)/eta)^(-1), and choose a
periodic vertical graph extension v(y,s)=u(y)zeta(s) with
cutoff supported away from the second interface and
M=||grad v||∞ sufficiently small. Then the following reference
quadratic forms give actual conductivity shifts up to a
multiplicative factor 1+O(M), uniform in eta:

    A-e·K e    ~  (1-eta)^2 Σ_{k≠0}
                      (k·e)^2 |u_hat(k)|² / [q D_eta(q)],
    K_nn-H    ~  H²(eta^(-1)-1)^2 Σ_{k≠0}
                      q |u_hat(k)|² / D_(eta^(-1))(q).

Here e is any tangential unit vector and the relation “~”
means a quantitative multiplicative interval with factor
1+O(M), not a limit requiring high frequencies. Reference
coefficients are computable from just slab widths and Fourier
modes. If the first sum vanishes the shift is zero exactly.
The model has no claim that finite physical read spectra are
known without an independent acquisition procedure.

## Exact two-interface impedance

On a flat layer of thickness a, the mode variational solution
with prescribed values Z_0,Z_1 on the ends minimizes
∫(|f'|²+q²|f|²) and gives its endpoint energy matrix

    q [[coth(qa), -csch(qa)], [-csch(qa), coth(qa)]].

This follows by solving f''=q² f and integrating [bar(f) f']
on the two ends. Both layers share the same two interface
values by periodicity. Add their weighted endpoint
matrices, fix the value at the active interface and minimize
over the other. The resulting Schur complement is q D_b(q),
using b=eta for the scalar potential. For the complementary
normal flux mode use its normal amplitude f(s) and
minimize the tangential components subject to zero divergence;
the integral is (1/q²)∫(|f'|²+q²|f|²)
with reciprocal phase weights, so the impedance is
D_(eta^(-1))(q)/q. No continuity of tangential flux is imposed
in this complementary calculation, only normal trace
continuity. Using the linear tangential and complementary
normal forcing formulas from the flat-layer pullback
calculation and minimizing/maximizing against these impedances
gives the displayed forms. The actual pulled-back forms are
multiplicatively within 1+O(M) of the reference forms, while
the forcings are exactly linear and the respective direct
constant-field energies are exactly unchanged by the zero
mean. Thus the comparison has no additive error of larger
order on weak Fourier modes.

For q≥2pi and p fixed, D_b(q) is between
c_p (1+b) and C_p(1+b) uniformly in b>0. Use the two-sided
tanh/coth test on fixed shorter adjacent intervals, or
directly the Schur complement. In particular
K_nn-H is comparable to
H²(1-eta)²/[eta(1+eta)] times ||u||_(dot H^{1/2})²,
and the tangential deficit is comparable to
(1-eta)²/(1+eta) times ||∂_e u||_(dot H^(-1/2))².
These are not roughness height variances.

## Balanced local perturbations do not cancel

Take disjoint tangential boxes of scale ell occupying a fixed
positive portion of the interface, with their number of
order ell^(-(d-1)). In each put a smooth radial or otherwise
nontrivial mean-zero bump of amplitude t and common profile,
multiplied by an arbitrary sign ±1. The graph matches the
flat phase volume in *every realization*. Choose t/ell
sufficiently small and t/ell² bounded by a fixed small
curvature constant if a fixed reach floor is needed. Use a
vertical cutoff of width of order ell so M=O(t/ell).
Then at any fixed nontrivial contrast the tangential loss
and normal gain are both of order t²/ell, uniformly over
all sign assignments (for tangential load choose a profile
with nonzero derivative in that direction). Relative
constants can be taken uniform for eta bounded away from 1,
including arbitrarily high contrast. At reach-limited
t∼ell², the bias is of order t^(3/2). A symmetric sign
distribution does not remove it.

For the upper bound, by the disjoint profiles
||u||_2≤C t and ||grad u||_2≤C t/ell; interpolation in
Fourier space gives Σ q |u_hat|²≤C t²/ell, and
(k·e)²/q≤q. For the lower tangential bound, pick in each
box a compact local scalar test of the form
phi_j(y) zeta_j((s-s_0)/ell), with phi_j a rescaled
derivative of the reference bump profile along e. Give
the test the same sign as the bump, with a common choice of
overall sign, so every pairing against the actual
signed phase change or against ∂_e u is coherent. Each
scaled interface pairing has magnitude c t ell^(d-2),
and its test-gradient energy is O(ell^(d-2)).
The compact tests can be chosen disjoint. Sum and optimize
the common coefficient in the energy, giving
number·t²ell^(d-2) of deficit, of order t²/ell.
For the normal bound build disjoint solenoidal tests
by taking the row divergence of each scalar test times
the constant skew matrix (n⊗e-e⊗n). Their normal traces
are the tangent derivatives of those scalars. Choose their
signs to add the pairings with u; their unweighted squared
flux norms have the same O(ell^(d-2)) scale. In the dual
quadratic the reciprocal cost is at most eta^(-1) times
that norm, so the same optimization gives the lower normal
gain of order [H²(1-eta)²/eta] t²/ell. The lower and
upper have comparable relative contrast factors because
p is fixed. This proves a deterministic statement for
every sign pattern, not a concentration model for actual
manufactured defects.
