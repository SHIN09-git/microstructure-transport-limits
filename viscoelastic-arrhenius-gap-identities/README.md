# Arrhenius activation-gap identities for passive viscoelastic composites

Research note, author-checked and not peer reviewed. This is a scalar measured load response, not an assertion of experimental validation or a publication-priority claim. It extends the [fixed two-rate horizontal-shift test](../viscoelastic-two-phase-time-temperature-rigidity/README.md) and can consume invariant intervals from [finite-band dissipation](../viscoelastic-time-temperature-four-reading-certificate/README.md). Thermorheologically complex composites were studied by [Brinson and Knauss (1991)](https://doi.org/10.1016/0022-5096(91)90009-D); the statements here specify conditions and simple exact identities in the Arrhenius setting.

For a fixed periodic geometry consider a positive uniformly elliptic relaxed constitutive tensor C0, finitely many bounded positive-semidefinite mechanism tensors Mj, and local modulus C(s,beta)=C0+sum_j Mj*s/(s+rj(beta)), with rj=pj exp(-Ej beta), pj>0. Beta is inverse absolute temperature in reciprocal-energy units. An index represents one activation energy and prefactor, with any spatial dependence in Mj. Fix a nonzero macroscopic strain (or the scalar analogue). Let H be its effective energy and u0 and uI its unique equilibrium strain fields at C0 and CI=C0+sum Mj. Define Aj=<u0:Mj:u0>, Bj=<uI:Mj:uI>. These are nonnegative and do not depend on beta. The first small-s coefficient L and minus first large-s inverse coefficient B are sum Aj/rj and sum Bj*rj respectively: expanding C in L-infinity at each endpoint and differentiating the minimized uniformly convex quadratic energy gives those endpoint fields. For clarity, the corrector changes by O(||delta C||_infty) in L2 by coercivity applied to the difference of the weak equations, and the quadratic energy derivative has an O(||delta C||_infty²) residual.

## Three temperatures test a common activation energy

Under a horizontal rescaling s↦as, L↦aL and B↦B/a, so I=LB is invariant. It is a finite positive exponential sum

    I(beta)=sum_(i,j) (Ai Bj pj/pi) exp((Ei-Ej) beta).

Assume both endpoint active sets are nonempty. If at least one pair Ai Bj>0 has Ei≠Ej, then I'' is strictly positive everywhere and three distinct inverse temperatures cannot share the same I; exact pure horizontal collapse of the three curves is excluded. Otherwise all indices active at either endpoint have a common E (because the cross pairs form a complete bipartite graph), and the invariant is constant. If **all** rates share E, the full curves co-scale exactly, because all local rates have the same multiplicative factor. Equality of visible energies alone is not asserted sufficient in the tensor case with endpoint-dark mechanisms. This is not a test allowing vertical rescaling or changing plateaux.

Quantitatively, pairing (i,j) and (j,i) in I'' gives the uniform lower bound

    m = 2 sum_(i<j) (Ei-Ej)^2 sqrt(Ai Bi Aj Bj).

By integrating the strong-convexity inequality, the average at beta-h and beta+h exceeds I(beta) by at least m h²/2. This lower bound is useful when two mismatching mechanisms are visible at both endpoints; strict convexity may hold even if m=0.

## Five equal steps in reciprocal temperature: geometry-independent gap

Exactly two visible rates, with both sensitivities strictly positive at both endpoints and no other contributions, give I(beta)=C+P exp(Delta beta)+Q exp(-Delta beta), P,Q>0 and Delta=E1-E2. Five equally spaced beta values (four spacings h>0) give five invariants Ik. For Jk=I_(k+2)-2I_(k+1)+Ik, each nonconstant geometric term is multiplied by its own squared forward difference factor. Therefore J0+J2=(2 cosh(Delta h)) J1. If Delta≠0, J1>0, and

    |Delta| = arcosh((J0+J2)/(2 J1))/h.

If Delta=0 all J vanish. The sign and absolute activation offset are not identified, and no five-reading claim is made: each number is an asymptotic invariant, or a certified interval from other frequency readings. With measurement intervals, outward interval propagation for all J and the ratio yields an outer interval when the lower bound on J1 is positive; intersection with [1,infinity) is understood. Near a vanishing gap second differences are small, so recovery need not be stable. A negative inferred curvature or a ratio entirely below 1 rejects this exact two-rate model if the intervals truly cover the invariants.

Run: `python3 check.py | cmp - replay.txt`. The exact rational check uses a geometric factor 2, not measured material data.
