# High-frequency selective contact readings are surface-local in a layered specimen

Author-checked research note; not peer reviewed. This extends the leading [homogeneous three-rail contact-difference coefficient](../miec-space-charge-selective-boundary-layer-inverse/README.md) to spatially varying bulk coefficients. It shows why interpreting that coefficient as bulk chemical capacity is unsafe for a chemically distinct surface layer.

Let σᵢ(x),σₑ(x),cᵢ(x),cₑ(x),ε(x) be positive Lipschitz functions bounded above and away from zero on [0,L]. Keep the same linear three-rail energy, positive finite resistive contacts and prescribed electrostatic terminal voltages. Define the dielectric series length R_ε=∫₀ᴸ dx/ε(x), and E_L=−1/[ε(0)R_ε], the left slope of the pure electrostatic unit-voltage profile. If only a known resistance h is added to the left contact of carrier i, then

    lim_(s→+∞) s [Y_h(s)−Y_0(s)]
      = E_L² [σᵢ(0)/cᵢ(0)] [(Rᵢ,L+h)^{-1}−Rᵢ,L^{-1}].

The same formula at the right uses the right slope and boundary coefficients. Thus the two-increment inversion still identifies the partial terminal resistance in this model, but the remaining multiplier is a boundary ratio times a calibrated dielectric field, not an average bulk ratio.

### Proof

Use the common electrostatic trial u_i=φ=φ₀, where φ₀ minimizes ∫ε φ′² with the two imposed endpoint voltages. At fixed terminal voltage its dielectric term is s/R_ε and its conductive part is bounded independently of s. Consequently the nonnegative storage terms give ||u_i−φ||₂=O(s^{-1/2}). Poisson's equation (εφ′)′=−Σ c_i(u_i−φ) gives uniform convergence of εφ′ to its constant electrostatic flux, by the fixed voltage constraint and the L¹ bound on that derivative. The minimizer also takes values in [0,1]: clipping all three potentials to that interval cannot increase any derivative or difference penalty, and preserves the imposed voltages. Therefore φ′ is uniformly Lipschitz, by Poisson and the coefficient bounds, and (σ_i φ′)′ is uniformly bounded.

For w_i=u_i−φ the scalar boundary-layer equation is

    −(σ_i w_i′)′ + s c_i w_i = (σ_i φ′)′.

Its contact condition uses the left outward derivative plus G_i,L w_i/σ_i(0) equal to φ′(0), and analogously right with the negative slope. The contribution of the bounded body right-hand side with homogeneous Robin conditions is O(1/s) uniformly, by the positive constant comparison functions ±K/s. For the remaining homogeneous equation, the endpoint flux Dirichlet-to-Neumann matrix divided by √s tends to diag(√(σ_i c_i)(0), √(σ_i c_i)(L)). To see this, characterize its quadratic form as the minimum of ∫[σ_i w′²+s c_i w²] with fixed endpoint values. An upper bound uses two disjoint cutoff exponentials with the endpoint coefficients. A lower bound restricts to two small end intervals, bounds their coefficients by their minima there, and frees the inner interval endpoints: the constant-coefficient Neumann minimum at each end is √(s σ_min c_min) tanh(δ√(s c_min/σ_min)) times the squared boundary value. Divide by √s, first send s→∞ then δ↓0. This gives the diagonal limit and only uses continuity at the surfaces. The finite Robin corrections are lower order. Hence √s w_i(0) tends to E_L sqrt(σ_i(0)/c_i(0)). The derivation is uniform for contact conductances in a fixed compact positive interval.

At fixed voltage ∂Y/∂Gᵢ,L=w_i(0)², so integrating along the controlled resistance interval proves the result. The leading unperturbed admittance satisfies Y(s)/s→1/R_ε. Without independent surface permittivity, that total series length does not alone give E_L.

### Coordinate sanity check

Under a smooth increasing relabeling y=f(x) fixing the endpoints, conductivities and permittivity transform with factor f′ and both storage coefficients with reciprocal factor 1/f′. The energy and all terminal readings are invariant. The pure dielectric slope changes by 1/f′, exactly canceling the squared scale from σ_i/c_i in the displayed boundary product. Thus the inferred quantity is unchanged by coordinate gauges of the full energy. Surface-local here describes the coefficient in this forward model, not a guarantee that an actual electrode has the assumed Dirichlet electrostatic condition or resistive interface.

Replay: python3 check.py | cmp - replay.txt.
