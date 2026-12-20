# Complete gauge of the one-sided chemical Green function

Author-checked research note; not peer reviewed. This is a characterization of the ideal linear chemical operator in the same two-rail class, not of all physical interfacial variables. It completes the [one-sided harmonic amplitude counterexample](../miec-one-sided-feedback-amplitude-gauge/README.md), using the classical inverse theorem for strings.

Let A,c be positive bounded bulk profiles on a fixed labeled specimen, d_L,d_R>0 the chemical Robin coefficients, and m_L(s) the calibrated left boundary Green function for the form ∫(A v′w′+s c vw)+d_L v(0)w(0)+d_R v(L)w(L). In resistance coordinates y=∫₀ˣA^{-1}, the physical region is (0,R), chemical storage density is ρ(y)=A(x)c(x), and the differential equation is −v_yy+sρv=0.

**Claim.** If d_L is independently fixed, m_L uniquely determines R,d_R and ρ in resistance coordinates. If d_L is unknown, the exact ambiguity of this calibrated chemical Weyl datum is one harmonic-amplitude parameter in addition to arbitrary spatial coordinate reparameterization. Every candidate d̃_L in (0,1/m_L(0)) is realizable by that amplitude parameter, and there is no other chemical ambiguity in resistance coordinates.

### Fixed left boundary coefficient: reduce to an ordinary string

For the solution v normalized to v(0)=1 and satisfying the right Robin condition, the input relation gives v_y(0)=d_L−1/m_L(s). Replace the right Robin condition by a massless segment of length 1/d_R ending in a Dirichlet condition. Its derivative at y=R is −d_R v(R), so the extended string gives identical left behavior at every s. For spectral parameter z=−s, its Krein Weyl function in the convention of [Eckhardt and Kostenko, Theorem 6.1 and Proposition 7.3](https://arxiv.org/abs/1409.0139) is v_y(0)/z, since the normalized solution is θ(z,y)+z m_string(z) φ(z,y) with φ′(0)=1 and θ′(0)=0. Thus from m_L and d_L we know

    m_string(z) = [ d_L − 1/m_L(−z) ] / z.

The inverse string uniqueness theorem determines the extended interval and nonnegative mass measure. Its positive density support ends exactly at R since A,c are bounded below on the physical interval. The final massless segment then determines d_R. This recovers ρ in resistance coordinates, not A and c separately as functions of physical position.

### Unknown left coefficient: exact one-parameter ambiguity

The DC spring relation is 1/m_L(0)=d_L+1/(R+1/d_R), hence every valid d_L lies in the claimed open interval. Given two models with equal m_L, start from model 1 and put β=d_L,1−d_L,2, h(y)=1+β y. The interval condition implies β>−1/(R+1/d_R,1), ensuring h>0 on [0,R] and the transformed right Robin coefficient h(R)[d_R,1 h(R)+β] is positive. The amplitude substitution v=h u preserves the left boundary value and Green response, and changes the left Robin coefficient to exactly d_L,2 by its boundary term. In resistance coordinates it acts as

    ỹ = y/(1+β y),   ρ̃(ỹ)=ρ(y)(1+β y)^4,
    d̃_R = (1+βR)[d_R(1+βR)+β].

Now invoke the fixed-d_L result: model 2 and the transformed model 1 are the same in their resistance coordinates. Conversely the transformation realizes precisely each candidate d̃_L in the interval without changing m_L. Every common resistance-coordinate pair (R,ρ) has arbitrary positive physical-coordinate representatives: given an increasing map y(x) onto [0,R], set A=1/y′ and c=ρ(y)y′, restricting to the bounded positive class. These are the familiar coordinate changes, distinct from the amplitude gauge which changes ρ and d_L.

This classifies the **chemical Green function** ambiguity. Adding a complete electrical forcing and baseline may constrain admissible amplitudes; the [previous explicit family](../miec-one-sided-feedback-amplitude-gauge/README.md) proves that it does not always remove them. Knowing a left partial-contact calibration or labeled two-ended chemical data can remove this particular amplitude ambiguity, but finite-band stability is not implied by classical exact inverse uniqueness.

Replay: python3 check.py | cmp - replay.txt. The exact arithmetic test verifies the Möbius transformation, endpoint stiffness and admissible negative parameter case.
