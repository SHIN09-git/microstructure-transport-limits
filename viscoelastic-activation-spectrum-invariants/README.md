# Which activation spectrum is carried by horizontal-shift invariants?

Author-checked research note; no experiment, peer review or priority claim. This is a parallel scalar geometry, not a theorem for general heterogeneous tensor composites. It follows the [Arrhenius endpoint-invariant derivation](../viscoelastic-arrhenius-gap-identities/README.md).

Use a laminate whose layers have a common scalar relaxed modulus C0, local single-rate increments mj>0, and volume fractions fj>0. Impose the scalar load tangential to the layers, so the constant gradient solves the cell equation and the effective transfer is the arithmetic average. Put M=sum fj mj and normalized weights wj=fj mj/M. Assume a common Arrhenius prefactor p and rates rj=p exp(-beta Ej). Define Z(beta)=sum wj exp(beta Ej), with Z(0)=1. At low s write H(s)=C0+L s-A2 s²+O(s³); at high s write H(s)=C0+M-B/s+O(s^-2). Then L=M Z(beta)/p, A2=M Z(2 beta)/p² and B=M p Z(-beta). Both I=LB/M² and J=M A2/L² are unchanged by any pure horizontal frequency shift.

## First invariant loses activation arrangement

I(beta)=Z(beta)Z(-beta) is precisely the Laplace transform of the law of the difference of two independent activation draws. Equality of I over any open interval is thus equivalent, for finite supports, to exact equality of weighted difference distributions (subtract two finite exponential sums and use their Vandermonde derivatives at any interior point).

Use equally weighted activation sets {0,1,4,10,12,17} and {0,1,8,11,13,17}, from [Bloom's classical 1977 homometric pair](https://doi.org/10.1016/0097-3165(77)90013-9). Each of the positive differences 1–13, 16, 17 occurs once; the reflected first set about 17/2 is not the second, and both minima are zero. Adding the same positive energy offset makes all activation energies positive. These examples therefore have the same I at every temperature but are not translates or reflections of each other. Their full transfer curves are not related by a horizontal shift at any fixed beta≠0: simple poles with strictly positive weights force the scale-matched rate multisets to coincide, which would force a translation of the activation sets. Equal I is not a certificate of superposition.

## One additional invariant recovers the centered activation distribution

J(beta)=Z(2 beta)/Z(beta)². With F=log Z and G=log J, G(beta)=F(2 beta)-2F(beta). If two such spectra agree on J on any open interval of positive beta, analyticity of positive real Z extends this equality across the whole real axis. Derivatives at zero give F^(k)(0)=G^(k)(0)/(2^k-2) for every k≥2, leaving only the mean activation F'(0) free. Indeed a direct formula for F_c=F-beta F'(0) is

    F_c(beta) = sum_{j=1}^infinity 2^(j-1) G(beta/2^j).

This follows by telescoping F(beta)=2F(beta/2)+G(beta/2) until 2^n F_c(beta/2^n)→0. Because F_c=O(beta²) locally the series converges, and exp F_c is the Laplace transform of the centered activation measure. Finite positive weighted spectra are uniquely determined by their transform as above. Repeated energies are recovered only through their total weight. A common energy shift is intrinsically invisible. The theorem neither needs the first invariant nor concludes anything from finitely many samples of J. The common prefactor assumption is essential to the stated identity; an unknown distribution of prefactors is not recovered.

A conditional error statement illustrates the sampling distinction. If activation support has width at most D, then F'' is the variance under an exponential tilt and ≤D²/4. At beta>0 the exact truncation error after N>=1 dyadic values is 2^N F_c(beta/2^N), in [0,D² beta² 2^-N/8]. If each measured G has absolute error at most epsilon, add (2^N-1)epsilon to the absolute error bound. This gives an O(D beta sqrt(epsilon)) scale when N can be chosen at balance **and the corresponding small inverse temperatures are accessible**. It bounds a centered transform at one point, not a stable inverse for the activation locations, and use near beta=0 idealizes access to high absolute temperatures. In the actual finite temperature window, the uniqueness argument may be severely ill-conditioned.

Run: `python3 check.py | cmp - replay.txt`. Exact polynomial/rational synthetic self-check.
