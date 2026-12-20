# One face is enough for the sharp logarithmic layered flexoelectric inverse

Research draft, author self-checked; no independent review, simulation, or measured data. This completes the continuous-depth case of the [layered analytic texture](../flexoelectric-layered-textured-boundary/README.md), retaining its fixed constitutive convention, grounded laterally periodic slab, prescribed analytic actuator with all lateral harmonic amplitudes exp(−σn), and known zero contrast collars. The normalized bottom conormal flux map is the only detector; no data from the upper face are used. The general multidimensional coefficient class still has a [finite-actuator obstruction](../flexoelectric-finite-smooth-boundary-no-go/README.md). For binary layered priors the [separate finite-mode theorem](../flexoelectric-binary-layer-sharp/README.md) gives different rates.

**Result.** The exact bottom flux from this one actuator identifies arbitrary L² layered contrast in the known interior support. For a fixed integer r≥1 and a bounded H^r contrast class, the optimal deterministic L² recovery error under bottom-map L² noise ε is order log(1/ε)^(-r). Thus the second face does not improve the worst noise exponent under these hypotheses. It may improve constants; none are asserted universal or instrument-independent.

## Analytic use of the missing zeroth moment

The n-th scaled bottom coefficient, n≥1, gives
     
     ∫ cosh[n(L−z)] g(z)dz = ∫ T_n(x) dμ(x),

where x=cosh(L−z) and dμ=g(z(x)) (x²−1)^(-1/2)dx is a signed absolutely continuous measure supported in a fixed [a,b] with a>1 by the known collar. Scaling the noisy coefficient incurs at most C ε exp(C₀ n), by the same sinh(nL)/(n f_n) factor as in the two-face model. The data do not contain the zeroth Chebyshev moment, but complete knowledge of n≥1 still determines μ. If two candidates have all those differences zero, their signed difference agrees, on every polynomial, with its own total mass times the arcsine probability on [−1,1], whose nonconstant Chebyshev moments vanish. Polynomial density on the union compact interval and disjoint supports force both measures zero.

For a quantitative version, let λ be that arcsine probability and define
   
     p_d(x) = (b−x)^(2d) / ∫_(−1)^1 (b−t)^(2d) dλ(t).

Then p_d has Chebyshev constant coefficient 1; on [a,b] it is uniformly O(q^d) for some q<1 since the denominator is bounded below by λ([−1,−1/2])(b+1/2)^(2d). Its other coefficients have sum at most exp(C d): on [-1,1] its sup norm has that bound, and each Chebyshev coefficient is a bounded weighted integral. Let P_j be the orthonormal Legendre polynomial on [a,b]. Its Chebyshev coefficients in the [-1,1] convention are also bounded in sum by exp(Cj) using the fixed affine transform and the Legendre recurrence. If c_j=∫P_j dλ, the polynomial P_j−c_j p_d has no constant Chebyshev coefficient and approximates P_j on [a,b] with error at most exp(Cj) q^d. Choose d a sufficiently large fixed multiple of m for all j≤m. The coefficient error for those Legendre tests is then O(exp(−c m)) times the bounded L¹ prior plus ε exp(C′m) from the measured Chebyshev coefficients. The densities of μ have fixed H^r bounds on a slightly larger [a,b] still separated from 1, via the smooth depth transform and zero collars. Their Legendre truncation costs O(m^-r), by the same cosine approximation as in the two-face note. Hence m proportional to log(1/ε) with small fixed constant gives the upper rate. The lower bound in the two-face theorem applies a fortiori to bottom-only data: the same signed short-bump profiles match all low moments in both directions and have exponentially small high outputs at both faces. This is why the absence of T₀ does not create an extra logarithm.

Run python3 check.py | cmp - replay.txt for an exact finite example of the missing-constant polynomial adjustment. The reliance on exponentially small texture and transfer amplitudes is explicit, not a numerical conditioning guarantee.