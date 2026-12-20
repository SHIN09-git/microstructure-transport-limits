# Two thermal readouts restore full Boltzmann joint-spectrum identifiability

Research draft, author self-checked; no independent review or experiment. This result uses the full energy-conserving linear relaxation-time model in the infinite medium, with mode-by-mode heat-capacity-proportional impulse, absolute relative normalization of the two readouts, and a compact even velocity law. The “pseudotemperature” T is the collision-weighted variable in [Minnich, Phys. Rev. B 91, 085206](https://doi.org/10.1103/PhysRevB.91.085206), Eqs. (1)–(5). The distinct second readout is normalized total deviational energy. Their assumed separate accessibility is an experimental design hypothesis, not a claim of available instruments. A pseudotemperature-only inverse has exact nonuniqueness even with [all wavevectors](../phonon-bte-all-direction-continuum-gauge/README.md).

**Theorem.** Let ν be the probability law of normalized weights C a on compact (a,v) with 0<a_min≤a≤a_max, v∈R^d, and assume ν(a,v)=ν(a,−v). Subject to the known relative normalization, exact complex Laplace–Fourier pseudotemperature H and normalized energy E on any nonempty open positive-Laplace/wavevector set determine the joint probability ν uniquely unless v≡0. If all v vanish, both readouts are 1/s independent of the collision rates. To recover overall heat-capacity scale, an independent absolute capacity is still needed; microscopic modes with identical (a,v) are not separately identified. No finite-error or finite-reading bound is claimed.

## Two identities

Put W=s+a+i q·v, X=s∂_s+q·∇_q,

     M=∫log W dν,  J=∫a^(-1)dν,  U=J^(-1)∫a^(-1)log W dν.

Then H=M_s/(XM). In the mode equation the transformed energy of a mode is C (aH+1)/W per unit impulse, so summing and dividing by total C gives E=U_s+(H/J)M_s. Direct differentiation gives XU=1−M_s/J. Consequently

     (H X−∂_s) M=0,      (H X−∂_s) U=H−E.

The denominator of H stays nonzero for s>0 from |a/W|≤a/(s+a)<1. All dependence is real analytic there, as is E. Thus equality of the two readouts on the open set extends to the full positive-s domain.

## Injectivity

Suppose two spectra have the same readouts, with the notation indexed by 1,2. Fix a wavevector direction e with positive ∫(e·v)^2 dν₁ and inspect q=re, r>0 small. In a neighborhood of any (s₀,0), M₁ is real (by parity) and M₁,s>0 at r=0. Use local coordinates (m,r) with m=M₁. The common operator L=HX−∂s is tangent to levels of m and has r-component rH≠0 for small positive r. Since L M₂=0 and L(U₂−U₁)=0, write M₂=f(m), U₂−U₁=g(m) locally (also at r=0 by continuity). From the XU identity and XM₁=M₁,s/H,

     g′(m) = H[1/J₁−f′(m)/J₂].

At fixed m near M₁(s₀,0), H is *not* constant as r varies. Indeed set m₀(s)=M₁(s,0), D(s)=∫(e·v)^2/(s+a)^2 dν₁>0. Uniform expansion at small r gives M₁=m₀(s)+r² D(s)/2+O(r⁴). The fixed-m level through s=s* at r=0 has s=s*−r²D(s*)/[2 m₀′(s*)]+O(r⁴). Along it,

     H^(-1)=s+r M₁,r/M₁,s
            =s*+r²D(s*)/[2 m₀′(s*)]+O(r⁴).

The coefficient is strictly positive. Thus g′=0 and f′=J₂/J₁ on a nonempty level interval. On q=0 this implies M₂,s=(J₂/J₁)M₁,s first for s in an interval, then for all s>0 by analyticity. Since s M_i,s→1 at infinity, J₂=J₁. Then M₂−M₁ at q=0 is a constant equal to zero by M_i(s,0)−log s→0. In particular the two M coincide on an open subset of the selected line. For every other wavevector direction, the same local level argument at r>0 gives M₂=f_e(M₁). On r=0 the two M are already equal, forcing f_e to be the identity locally, whether or not that direction transports. Analytic continuation along each line yields M₂=M₁ on the full domain. Finally expand M−log s at s=∞ for each q; equality fixes all moments ∫(a+i q·v)^n dν. Their polynomial coefficients in q are nonzero multiples of every mixed moment. Polynomial density on the compact rate/velocity support determines ν.

If ν₁ has v≡0, H=E=1/s by the formulas; any other even spectrum giving H=1/s on every q must also have v≡0 since the small-r H^(-1) coefficient at fixed s is D(s)/m₀′(s) if it has a transporting direction. Within this degenerate case no rate distinction is possible.

Run python3 check.py | cmp - replay.txt for a rational coefficient verification. The proof is about hypothetical separate ideal readouts; it does not imply that a temperature detector provides both.