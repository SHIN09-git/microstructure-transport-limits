# Counterflow identifies the shunt in resistance depth, not in physical depth

Author-checked research note, not independently reviewed or measured. The result is for a linear one-dimensional two-rail transmission line with separately addressable rail terminals, positive smooth coefficients, a calibrated separable shunt law, and no extra unknown terminal impedances. It does not establish that ordinary impedance experiments realize these boundary conditions.

## Model and data

For physical depth z in [0,d], let the two rail resistivities be r_i and r_e, and let the shunt admittance per physical depth be q c(z), with c>0. The calibrated scalar q may be continued analytically; proofs below use positive real q. Put R=r_i+r_e, t(z)=∫₀ᶻR, T=t(d), θ=r_e/R, b=c/R, and a=1/b. For prescribed total through-current J and ionic current p, the electronic current is J−p. The normalized scalar driving-point response is the stationary value of

    ∫₀ᵀ [(p−Jθ)²+J²θ(1−θ)+a(p')²/q] dt.

Boundary currents fix p(0),p(T). The three data are complete scalar traces for (J,p(0),p(T))=(0,1,0), (1,1,0), (1,0,0). For the first pattern the two left terminals carry equal and opposite currents, and the right terminals are insulated. This is not the same experiment as electronic-only through-current. Any real positive interval of q, or an exact harmonic interval with analytic continuation inside the resolvent domain, suffices for the identity theorem. No stability under noisy analytic continuation is asserted.

## Counterflow trace

For J=0, the minimizer solves −(a p')'+q p=0 with p(0)=1, p(T)=0. Integration by parts gives M(q)=q Z_cf(q)=−a(0)p'(0), which does not involve θ. Set x=∫₀ᵗa^(-1/2), L=x(T), ρ(x)=a(t(x))^(1/4), and u=ρp. Direct differentiation gives a p_t=ρu_x−ρ_xu and −u_xx+V u+q u=0, where V=ρ_xx/ρ. In particular

    M(q)=ρ(0)² m(q)+ρ(0)ρ_x(0),    m(q)=−u_x(0)/u(0),    u(L)=0.

For bounded V the normalized Schrödinger boundary energy is bracketed by the corresponding constant potentials ±||V||∞ when q is sufficiently large. Those exact responses are sqrt(q±||V||∞) coth(L sqrt(q±||V||∞)), so m(q)=sqrt(q)+O(q^(-1/2)). Consequently ρ(0)^2 and ρ(0)ρ_x(0) are the leading and constant coefficients of M at large positive q. The data now identify m, hence the Dirichlet length L (its poles are the Dirichlet eigenvalues with sign reversed, with no cancelled pole because a nonzero Dirichlet eigenfunction cannot also have zero boundary derivative). Recover V by the classical finite-interval Weyl-function uniqueness theorem, then ρ by the initial-value problem ρ_xx=Vρ. Finally t(x)=∫₀ˣρ² and b(t(x))=ρ(x)^(-4). In particular T need not be separately supplied.

Classical ingredient: Barry Simon, [A new approach to inverse spectral theory, I. Fundamental formalism](https://annals.math.princeton.edu/1999/150-03/p07). The shunt calibration and gauge below are applications to the prescribed rail measurements, not new inverse spectral theorems.

## Through-current traces

With a known, let A=−(a d/dt)' with zero Dirichlet endpoints and real orthonormal eigenpairs (λ_n,ψ_n). Let ℓ be the A-harmonic function with boundary values (1,0). Subtract the known harmonic-gradient term ∫a(ℓ')²/q from the (1,1,0) trace; no such term occurs for (1,0,0). The difference of corrected traces is

    Σ λ_n/(λ_n+q) (ℓ_n²−2 θ_n ℓ_n).

Indeed the harmonic gradient is orthogonal to zero-boundary gradients; minimization in each eigenmode gives the displayed diagonal weight, and the common integral θ(1−θ) cancels. The series is locally normally convergent away from poles by Cauchy–Schwarz. Integration by parts gives λ_n ℓ_n=a(0)ψ_n'(0)≠0. Taking each residue therefore gives θ_n. This proves exact uniqueness of (T,b,θ) and sufficiency, not necessity, of the three traces.

## Exact physical-depth gauge

Conversely fix the recovered data (T,b,θ) and choose *any* smooth increasing map t(z) with t(0)=0 and t(d)=T. Set

    r_e(z)=θ(t(z)) t'(z),
    r_i(z)=(1−θ(t(z))) t'(z),
    c(z)=b(t(z)) t'(z).

All prescribed terminal responses, even with other current patterns, remain equal. This follows from the same variational form after changing variables; the transformations preserve the physical boundary patterns and total differential currents. The family can preserve t' at both endpoints while changing in the interior. By the proved uniqueness, these maps exhaust the ambiguity in the coefficient profiles in the stated class. If instead a strictly positive capacitance profile c(z) is measured independently in physical depth, the unique map is given by ∫₀ᵗb=∫₀ᶻc; independently knowing R likewise removes the gauge. A total capacitance alone does not: its value is the same ∫₀ᵀb for every map.

The check is an exact polynomial reference case V=0 with ρ(x)=1+x/2, a nontrivial shunt, analytic flux and limit at q=0; it also checks a nonidentity physical map preserving endpoint slopes and total capacitance. It supplements, not replaces, the proof. Run python3 check.py and compare replay.txt.
