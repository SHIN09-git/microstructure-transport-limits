# Even band-limited cubic texture gives exponentially ill-conditioned elastic moments from an incomplete pole belt

Research draft, author self-checked; no independent review or diffraction experiment. [Roe](https://doi.org/10.1063/1.1714396) gives the harmonic inversion framework and [Zuo, Humbert and Esling](https://doi.org/10.1107/S0021889892004874) connect the elastic average to low harmonic moments. The [smooth partial-figure ambiguity](../texture-incomplete-pole-figures-no-go/README.md) disappears if a finite bandlimit is enforced. Here we show that *even the target degree-4 elastic moment*, not just a detailed high-frequency ODF, becomes exponentially sensitive as the allowed cutoff increases. This is a zonal cubic {100} idealization, not a complete conditioning statement for arbitrary detector geometry or an ODF prior measured in a sample.

**Model.** Let t be the pole cosine from a fixed sample z-axis. For cubic {100} use axisymmetric (zonal), even pole figures, normalized so differences f(t) have zero mean. Their degree-2 coefficient is zero identically: the cubic average of the coordinate-axis quadrupole vanishes. With angular cutoff L even, the locally attainable differences are precisely even polynomials of degree ≤L orthogonal to 1 and P₂. Indeed the symmetrized zonal-input-to-pole multiplier is [1+2 P_l(0)]/3 for even l, zero at l=2, and nonzero at every even l≥4 (bounded below by 1/12 as in the partial-figure note). Any such perturbation can be realized by inverse multipliers in a finite sum and scaling around the positive uniform ODF. No lower bound on the amplitude of that admissible scaling, across all L, is needed for the linear condition number.

Suppose the entire equatorial belt |t|≤c is observed, 0<c<1 fixed. Define the target condition number as
  
     K_L(c) = sup |∫_(−1)^1 P₄(t) f(t)dt| / sup_(|t|≤c)|f(t)|,

for nonzero differences in that admissible degree space. Let R(c)=1/c+sqrt(1/c²−1). Then for large even L
   
     c₁(c) L^(−5) R(c)^L ≤ K_L(c) ≤ c₂ R(c)^L,
     hence lim_(L→∞, L even) K_L(c)^(1/L)=R(c).

This is an exact limiting exponential rate for the low elastic target. It is not a finite point-sampling estimate or a claim that all physical ODFs have comparable high-degree amplitudes.

## Proof

For the upper, the usual Chebyshev extremal bound outside an interval gives |f(t)|≤T_L(|t|/c) sup_(|t|≤c)|f(t)| for |t|≥c. It follows directly from the Chebyshev alternation points on the measured interval, comparing a polynomial normalized on that interval to T_L by the sign changes that would follow if it exceeded T_L at an outside point. On |t|≤1 this is at most R(c)^L times the measured sup. Integrating against P₄ gives the upper bound, even without orthogonality constraints.

For the lower use L=2n+4. Let w(t)=T_n(t/c)^2 and choose the monic quadratic Q_n(x) orthogonal to 1,x under the positive distribution of x=t² induced by w(t)dt on [−1,1]. Its two roots lie strictly in (0,1), by the usual sign-change argument for orthogonal polynomials (otherwise a lower degree polynomial matching the sign would have nonzero pairing). Put f(t)=w(t) Q_n(t²). This polynomial is admissible and |f(t)|≤1 in the observed belt, since both root factors have size ≤1 on x∈[0,1] and |T_n(t/c)|≤1 there. Moreover

     ∫ P₄(t) f(t)dt = (35/8) ∫ w(t) Q_n(t²)^2 dt,

by orthogonality and monicity (P₄'s leading coefficient is 35/8). In the near-endpoint interval t∈[1−1/n,1], for sufficiently large n we have T_n(t/c)≥C R(c)^n: express it by the hyperbolic cosine of n arcosh(t/c), whose argument differs from n arcosh(1/c) by a bounded amount on that interval. Change variable x=t² in the same interval, whose length is comparable to 1/n and Jacobian bounded above and below. Every monic quadratic has squared L² norm at least C times the fifth power of an interval's length, by translating/scaling to [0,1] and minimizing over its two lower coefficients (or by the monic degree-two Legendre norm). Thus the numerator is ≥C R(c)^(2n) n^(−5). Since L=2n+4, the fixed extra factor R(c)^4 is absorbed in c₁(c). This lower construction has exactly zero mass and degree-2 component; a naive detector-tail example with large low-degree bias would not satisfy the cubic pole constraint.

Run python3 check.py | cmp - replay.txt for the exact monic degree-two interval norm and illustrative exponential base. No detector, signal-to-noise budget, or material texture truncation was experimentally estimated.