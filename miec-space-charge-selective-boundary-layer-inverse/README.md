# Selective contact actuation with dielectric displacement: a boundary-layer inverse

Author-checked research note; not peer reviewed. In the [homogeneous linear three-rail model](../miec-space-charge-carrier-blind-manifold/README.md) with electrostatic potential fixed at the electrode voltages (Dirichlet), retain finite partial contact resistances, Poisson coupling and dielectric current. The reduced-circuit high-frequency intercept used in the [electroneutral intervention](../carrier-selective-miec-resistance-intervention/README.md) is not present: the measured admittance instead starts with s ε/L. A different, explicit boundary-layer coefficient isolates each actuated carrier contact without ignoring this displacement.

### The high-frequency coefficients

Use a unit terminal voltage drop, real positive Laplace variable s, and w_i=u_i−φ. Let D_i=c_i/σ_i and let E=−1/L be the slope of the affine electrostatic potential. The field equations give

    w″ = [s diag(D_i) + 1 cᵀ/ε] w,
    w_i′ outward + (G_i/σ_i) w_i = E_i at the endpoints,

where E_i=φ′(0) at the left and −φ′(L) at the right (shared across carriers). The second equation is the finite conductance contact condition and the outward derivative is −w′ at 0 and +w′ at L. Then

    √s w_i(0) → E/√D_i,          √s w_i(L) → −E/√D_i,
    √s [ Y(s)−s ε/L−S/L ] → −(2/L²) Σ_i σ_i^{3/2}/√c_i.

To justify the boundary limits, compare the minimizing energy to the common affine trial u_i=φ. The trial energy is s ε/L+S/L, while ∫ε φ′²≥ε/L by the fixed boundary voltages. Hence the storage term gives ||w||₂=O(s^{-1/2}) and Poisson's equation gives ||φ″||₁=O(s^{-1/2}), so the boundary slopes tend to E. The constant coefficient matrix for w is similar to a positive symmetric matrix by diagonal weights √c_i. Its principal square root P_s satisfies P_s/√s→diag(√D_i). The exact endpoint Dirichlet-to-Neumann matrix has blocks P_s coth(LP_s) on the diagonal and −P_s csch(LP_s) off the diagonal; dividing by √s yields the diagonal limit. The additional finite boundary contact coefficients disappear at this scale, proving the claims for w. The estimates are uniform over contacts in compact positive ranges. Finally integrate the total conserved current jᵢ+jₑ+j_displacement over the length:

    L Y(s) = s ε + S + Σ_i σ_i [w_i(0)−w_i(L)].

This gives the admittance expansion.

### Selective actuation isolates a contact coefficient

Apply a known added resistance h to just carrier i at one endpoint; write Y_h for its admittance. Differentiating the variational value with respect to the contact conductance G_i gives ∂Y/∂G_i=w_i(endpoint)² at fixed voltage. The boundary limit, uniform on the finite interval of actuated conductances, gives

    lim_(s→+∞) s [Y_h(s)−Y_0(s)]
      = (σ_i/(c_i L²)) [(R_i+h)^{-1}−R_i^{-1}].

Let A_h=−lim s(Y_h−Y_0)>0. The exact ratio h/A_h is affine in h, with intercept-to-slope ratio R_i and slope c_i L² R_i/σ_i. Thus **two known positive increments** identify R_i and c_i/σ_i. The difference automatically cancels the much larger shared dielectric and ordinary conductive terms. Absolute calibration and unchanged bulk state are still required; extracting a coefficient of order 1/s is not a finite-noise guarantee.

### What can be recovered

The original two-thickness quasi-static part remains exact: at DC displacement drops out and the two total rail resistances are independent parallel paths, so carrier-selective DC increments identify both labeled partial conductivities and both sums of rail contact resistances. Actuating the ionic contact alone also identifies its labeled endpoint resistor, its opposite resistor by the DC sum, and c_i. The other carrier's storage coefficient then follows from the unperturbed √s expansion after ε is identified from the leading slope. To resolve and label both endpoint contact resistances of the electronic carrier as well, actuate that carrier at one endpoint in the same calibrated manner, then use its DC sum. These are ideal full-spectrum limits, not practical high-frequency recommendations. Frequency-dependent contacts, non-Dirichlet electrostatic boundary layers, inhomogeneous coefficients and physical changes induced by perturbation are outside the theorem.

Replay: python3 check.py | cmp - replay.txt. The rational test checks the contact-difference coefficients and storage/transport ratio reconstruction.
