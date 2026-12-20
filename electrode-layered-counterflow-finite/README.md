# Finite counterflow calibration for an unknown layered shunt

Author-checked mathematical note, not independently reviewed or measured. Extends the ideal one-dimensional calibrated two-rail [counterflow model](https://github.com/SHIN09-git/microstructure-transport-limits/blob/b8764350c2fbeab72ddd4375f26d88eb3839d6d0/electrode-counterflow-shunt-gauge/README.md). Here the shunt in resistance depth is piecewise constant rather than smooth. No assertion about standard instrument wiring, sensitivity, or analogous count for harmonic-axis samples.

## Exact finite samples

Let a=1/b be positive, with at most N constant layers; neighboring equal values are merged. Write k_j=sqrt(a_j), h_j for each layer's resistance thickness, and l_j=h_j/k_j for its optical thickness. These parameters, including the number of layers and total thickness, may all be unknown. The counterflow output is M(q)=q Z_cf(q); put s=sqrt(q)>0. On a layer transport the state (p,−a p'/s) from its right face to its left face. Direct solution of the constant coefficient equation gives

    P_j(s) = [[cosh(s l_j), sinh(s l_j)/k_j],
              [k_j sinh(s l_j), cosh(s l_j)]].

The right Dirichlet condition gives the state proportional to (0,1), so M(s²)/s=P_22/P_12 for P=P_1...P_m. All P_12 are positive for s>0. Each product entry is a sum of at most 2^m exponentials with real exponents signed sums of the optical thicknesses. If two profiles match at 4^N distinct positive s, cross multiplication yields an exponential polynomial with at most 4^N distinct exponents and that many zeros. It must vanish identically: for a nonzero sum of K distinct real exponentials, factor out the smallest exponential and differentiate; Rolle induction gives at most K−1 distinct zeros. Therefore all positive counterflow responses agree.

Reconstruction from that trace is unique. The normalized characteristic k of the first layer is the limit m(s)=M(s²)/s as s→∞. If m_next denotes the input response just inside the next layer, with m_next=+∞ for a right Dirichlet end, matrix multiplication gives

    r(s) = (m(s)−k)/(m(s)+k)
         = exp(−2 s l) (m_next(s)−k)/(m_next(s)+k).

By backward induction m_next tends to the next characteristic; the limiting reflection coefficient on the right is thus nonzero for merged layers, and is +1 at the end. Extract l=−lim(log|r|)/(2s) and the right reflection as exp(2sl)r. The limit +1 identifies termination, since no finite positive characteristic gives +1. Otherwise invert the reflection to obtain m_next and continue. Thus any 4^N positive sample positions identify the entire merged stack. This is an upper bound, not an optimal sample count or a numerically recommended scheme. Matrix propagation itself is classical; precedent in thermal diffusion: [Pailhes et al., Int. J. Thermal Sciences 53 (2012)](https://doi.org/10.1016/j.ijthermalsci.2011.10.005).

## Conditional Lipschitz inverse with a larger finite schedule

Fix bounded closed parameter ranges for k and l strictly above zero, and require adjacent k to differ by at least a positive fixed constant. Within each fixed length stratum, use the ordered vector (k_j,l_j). Take any 2·4^N distinct positive samples. The target map has full rank at every merged stack: suppose a parameter tangent kills all sample derivatives. The numerator of the derivative of P_22/P_12 is an exponential polynomial with each exponent carrying a polynomial factor of degree ≤1 and with at most 4^N distinct exponents. Distinct-zero count is at most 2·4^N−1 unless the polynomial vanishes: after factoring one exponential, differentiate twice to eliminate its degree-one factor and use Rolle twice, iterating (or only once if its degree is zero). Differentiating a different real-exponent block does not kill its top-degree coefficient. Hence the tangent kills the whole function.

For the full trace derivative, differentiating the matrix reflection identity shows ∂m→∂k as s→∞, since all tail derivatives are bounded at high s. The latter follows inductively from the reflection formula starting at the Dirichlet tail, with exponentially small corrections and derivatives O((1+s)e^(−2s l)). Thus ∂k=0. With r=e^(−2 s l)R, the identity ∂r=0 gives ∂R=2s R ∂l. As R has a nonzero limit and ∂R is bounded, ∂l=0. Then ∂R=0 for all s, so inversion gives zero derivative of the tail trace until all coordinates vanish. For the final layer R=1 directly gives the same step.

Full rank plus compactness gives a positive uniform lower singular value on each stratum. Smoothness on the full positive parameter box, including parameters between points of the stratum, bounds the Taylor remainder, so nearby parameter points have data separation at least a constant times their distance. For separated parameter points, compactness and injectivity give a positive data separation; different nonempty strata also have disjoint compact images. This proves uniform Lipschitz recovery for each stratum and separation of the number of layers under sufficiently small error. Constants may be very poor, and are not independent of prior/sample choices.

## Why the constant may be poor

For any two positive tails hidden behind the same lead layer (k,l), each input reflection has magnitude ≤r_* =exp(−2sl). Subtraction of m=k(1+r)/(1−r) gives

    |m_A(s)−m_B(s)|/k ≤ 4 r_* / (1−r_*)².

Thus a measurement band with s≥s_min>0 can be exponentially insensitive to changes behind a long optical lead even if the hidden changes are order one and the parameter count is small. This is not a time-domain or harmonic-axis estimate. The model still determines only resistance depth; a separate calibration is needed for physical depth. No suggested layer size is a manufacturing specification.

Exact rational checker: takes s=log 2 and optical thicknesses integral, compares ordered two-layer responses to direct hyperbolic transfer, proves the exact peeling and the tail mask with fractions. Run python3 check.py and compare replay.txt.
