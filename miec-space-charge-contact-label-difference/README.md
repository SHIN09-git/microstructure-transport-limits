# A selective boundary difference can label the other carrier's contacts

Author-checked research note; not peer reviewed. This refines the [linear three-rail boundary-layer inverse](../miec-space-charge-selective-boundary-layer-inverse/README.md), with homogeneous bulk, positive finite resistive contacts and electrostatic Dirichlet electrode voltages. It is an exact high-frequency coefficient statement, not a claim that the small signal is experimentally easy to resolve.

Write X=√s, d_j=√(c_j/σ_j) for the two carriers j=i,e and E=−1/L. Compare models A and B which are identical except for exchanging the two electronic endpoint conductances. At the left endpoint vary only ionic contact conductance from g₁ to g₂; for both models measure that change of admittance. Put Δk=(Gₑ,L^A−Gₑ,L^B)/σₑ. Then

    lim_(X→∞) X⁵ {
      [Y_A(X²;g₂)−Y_A(X²;g₁)] − [Y_B(X²;g₂)−Y_B(X²;g₁)]
    }
      = − 2 E² cₑ Δk (g₂−g₁) / [ ε dᵢ dₑ³ (dᵢ+dₑ) ].

Thus the left label is determined if the electronic contact values differ and the ionic control actually changes conductance. Two frequencies in an ordinary finite band do not give this limit.

### Local coefficients

Let D₀=diag(d_j), P=(X²D₀²+1 cᵀ/ε)^{1/2}. This is the positive-root matrix in a fixed positive definite similarity. Uniformly for fixed positive contact ranges,

    P = X D₀ + X^{-1}P₁ + O(X^{-3}),
    (P₁)_{jk}=c_k/[ε(d_j+d_k)].

Let K=diag(G_j/σ_j) at each endpoint. With exponential errors from the opposite end, the left boundary values satisfy w_L=(P+K_L)^{-1} 1 φ′(0) and analogously at right with sign reversed. Denote A-minus-B differences by Δ. First, φ′(0)=E+O(X^{-2}) in either specimen: the endpoint w are O(X^{-1}), and their two exponentially decaying boundary layers have L¹ norm O(X^{-2}), so Poisson's correction to the slope is of that order. The matrix inverse difference for the left electronic component gives to first order

    Δwₑ,L = −E Δk /(X² dₑ²) + O(X^{-3}),

with other leading components zero. To find the slope correction use the exact Poisson integral

    φ′(0)=E+ ε^{-1}∫₀ᴸ(1−x/L)cᵀ w(x) dx.

The weighted integral is cᵀ[P^{-1}w_L − P^{-2}w_L/L + P^{-2}w_R/L] up to exponential errors. Hence Δφ′(0)=−E cₑ Δk /(ε X³ dₑ³)+O(X^{-4}). This order has no right-contact contribution. The local inverse resolvent identity gives a second contribution for the ionic component: the i,e entry of (P+K_L)^{-1} is −(P₁)_{ie}/(X³ dᵢ dₑ)+O(X^{-4}), so the electronic contact change induces E (P₁)_{ie} Δk /(X⁴ dᵢ dₑ²). Combining it with the slope change multiplied by 1/(X dᵢ) gives

    Δwᵢ,L = − E cₑ Δk /[ ε X⁴ dₑ³(dᵢ+dₑ) ] + O(X^{-5}).

The envelope identity ∂Y/∂g=wᵢ,L² and wᵢ,L=E/(X dᵢ)+O(X^{-2}) therefore give the displayed limit after integrating over g. This explains why plain high-frequency smoothing loses the label at earlier orders.

### Why there are only two candidate labels after simpler data

The same local inverse expansion through order X^{-2} in each w, combined with the integrated total current, gives

    Y(X²) = X² ε/L + S/L 
            − [2/L²] Σ_j σ_j/d_j × X^{-1}
            + [1/L²] Σ_j (G_j,L+G_j,R)/d_j² × X^{-2}
            + O(X^{-3}).

The preceding selective inverse can already recover both bulk storage/conductivity pairs and both ionic contacts, and the sum of electronic resistances. This X^{-2} coefficient gives the sum of electronic conductances. A positive pair's sum of resistances and sum of conductances give its unordered values; the X^{-5} selective comparison separates the two labels when they are distinct. These are sequential exact analytic invariants and no numerical stability or real-cell fit is asserted.

Replay: python3 check.py | cmp - replay.txt (requires mpmath). The checker solves the full constant-coefficient boundary system at two finite high frequencies in high precision and checks convergence to the independently derived signed coefficient. It does not prove the asymptotic.
