# No-slip permeability from random phase probes: the sharp bit rate

Research stage, author-side self-check. In the registered separated graph-stack class of [no-slip fluid channels](../ct-porous-channel-stokes-imaging/README.md), the optimal fixed-confidence tensor error at fixed q phase-bit reads is
```
Theta((q g^2)^(-(beta+1)/2)),
```
for beta=2 (C^{1,1}) or fixed noninteger beta>2, and q g² sufficiently large. The upper bound allows the [nonanticipating conditional-label channel](../ct-stacked-nonanticipating-phase-noise/README.md) of known correctness gap at least g, with arbitrary conditional dependence on coordinate and observed past. The lower bound already holds for the independent symmetric channel of gap g and gives the algorithm exact pore volume for free. The result estimates actual no-slip Stokes response; the read budget does not include numerical PDE solution, and the oracle is not validated as a scanner.

## The second-derivative obstacle in the pilot, and its resolution

Reuse the fixed-order local spline projector and clipped dyadic pilot of [the scalar proof](../ct-stacked-noisy-phase-bit-minimax/README.md). Denote the final mesh h, the predicted endpoints H, and their residuals d=H_true-H. On a coarse success event of uniformly high probability the predicted channels remain separated. For j=0,1 their errors satisfy E||D^j d||²≤C h^{2beta-2j}; additionally
```
E||D²d||² ≤ C h^{2beta-4},     ||D²H||_infty ≤ C(1+log(1/h)).
```
Here D² includes weak derivatives of C^{1,1} true graphs. At j=2 the local spline projector approximates to O(h_l^{beta-2}) by Taylor and locality (just use Lipschitz first derivatives at beta=2, so the estimate is O(1)). When all ancestors through l of a fixed horizontal point are correct, the same local differentiation estimate applies to the interpolation of endpoint sample errors. Later capped corrections have Hessian norms bounded by C sum_{j>l} h_j^{beta-2}. For beta>2 that sum is O(h_l^{beta-2}); at beta=2 it is O(L-l). The probability that the first bad local level is no later than l is ≤C2^{-s(L-l)}, as above. The geometric moment sum beats the growing derivative factor (at beta=2 it beats (1+L-l)^2). Globally the capped deterministic increments alone give the claimed worst-case Hessian growth. This is why treating the final spline as if it had a uniformly bounded C^{1,1} norm is unnecessary and in general unjustified.

On an additional high probability event, ||d||∞/h+||Dd||∞→0, by the early uniform good levels, while h||D²d||∞≤C h(1+L)→0 even on this event without extra fine-level correctness. All pilot graphs have uniformly bounded C^{1,alpha} norm for fixed 0<alpha<1, again by summing the capped increments.

## Localized geometric comparison for Stokes

In the reference fluid move each wall by the map Phi=I+V with vertical displacement d(x) chi((z-H(x))/h), on its own width-Ch strip. Take fixed smooth chi equal to one near zero. Set A=|DV| and B=h|D²V|. Both are uniformly small on the good event. The map is a separated graph diffeomorphism. The chain rule and bounded slopes bound
```
A+B <= C [ |Dd| + h^-1|d| + h|D²d| + |d||D²H| ].
```
The final Hessian term comes from differentiating the cutoff twice; replacing it by an assumed class bound on the noisy pilot would miss that issue.

Use the velocity Piola transform. It preserves zero trace and divergence, and the constant applied force work is unchanged by periodicity and divergence (the exact extra integral is grad(e·V)·u). The gradient energy form is the fixed-geometry form plus its linearized perturbation and quadratic terms. For arbitrary tests, the differentiated Piola matrix multiplies the test velocity by D²V; the vertical-strip Hardy inequality bounds its energy operator by C(||A||∞+||B||∞), uniformly small. For the reference solution the uniform boundary C^{1,alpha} estimate gives |Du|≤C and |u|≤Ch in the strip. Thus the residual as a linear functional of the test gradient is bounded by C||A+B||_{L²(strip)}: terms on a test velocity cost at most h||D(test)||_{L²(strip)}, with the coefficient against the reference field in L². The fixed-field quadratic Taylor remainder has the corresponding squared bound, by bounded inverse/Jacobian and |u|≤Ch. Coercivity and the exact energy optimizer identity therefore give the same squared bound on the energy difference after the first shape derivative. Explicitly it is bounded by a constant times
```
h||Dd||² + h^-1||d||² + h³||D²d||² + h||d D²H||².
```
The last term has expectation O(h^{2beta+1}(1+log(1/h))²); all others are O(h^{2beta-1}). By Markov this is at most the desired O(h^{beta+1}) at fixed confidence, including the endpoint beta=2. The linear term is the signed Hadamard wall stress of the reference Stokes flow, multiplied by d horizontally, as in the [continuum no-slip derivation](../ct-porous-channel-stokes-imaging/README.md).

Apply the dyadic offset estimator and private continuation decoder of [the conditional-label result](../ct-stacked-nonanticipating-phase-noise/README.md) unmodified, with computed signed Stokes wall stress as the bounded weight. Its conditional mean is the exact linear term and its conditional centered blocks have zero covariance in temporal order. With O(h^-2) blocks the root mean-square sampling error is O(h^{beta+1}), and the sequential cap converts expected bit count O(g^-2 h^-2) to fixed budget with arbitrarily small prescribed failure probability. A constant number of fixed loads and polarization recovers the tangential tensor. The vertical force is a gradient within each channel and has zero response; no new readout is needed there.

## A genuinely nonconstant Stokes stress, and the lower bound

Take one straight lower wall z=0, and top wall H+t cos(kx), with k an integer torus mode wavenumber, use tangential load along the invariant y direction. The unique Stokes minimizer is a scalar Poisson velocity only in the y direction. At t=0 it equals P=z(H-z)/(2mu). Its first Eulerian derivative solves Laplace's equation on the flat strip, with top data (H/(2mu))cos(kx) and zero lower data; hence its top derivative is (H k coth(kH)/(2mu))cos(kx). Evaluation of P' at the moving wall contributes additionally t P'' cos(kx). The first change of upper normal shear is consequently
```
t/mu * (H k coth(kH)/2 - 1) cos(kx),
```
which is nonzero for kH>2. At zero amplitude the geometric tilt contributes no first-order normal correction. For fixed smooth single mode, the differentiation is justified by smooth pullback to the flat strip, elliptic regularity and inversion of a coercive form; equivalently take the usual Dirichlet Poisson first shape derivative. Thus a fixed nonzero sufficiently small t yields a smooth base with upper-wall stress separated on two open horizontal patches.

Place disjoint volume-balanced pairs of equal smooth horizontal bumps in those patches with independent fair signs; amplitudes kappa h^beta, horizontal supports of area comparable to h², and M comparable to h^-2 signed pairs. This fixes exact pore volume. Each read touches at most one hidden sign. The first-order signed weights are at least c kappa h^{beta+2}. The proven shape estimate bounds the nonlinear remainder uniformly by C kappa² h^{2beta-1}; at beta=2 choose kappa small, and at beta>2 let h decrease. For a symmetric flip channel with gap g, each adaptive answer conveys at most Cg² nats about all signs, and posterior signs remain independent conditional on transcript and private coordinates/coins: the transcript likelihood is a product of factors that each touch at most one sign. Choose M a sufficiently large fixed multiple of qg². Markov and product KL ensure with high probability that at least M/2 posterior probabilities remain in [1/4,3/4]. Thin these conditionally independent signs with fair-coin mixture weight 1/2. The weighted fair-sign interval bound (Sperner concentration, followed by dividing an interval into slices narrower than the minimum comparable weight) then excludes estimation at a small constant times h^{beta+1}, even with exact porosity. These steps are the same finite posterior argument as in the scalar proof; the stress separation and Stokes remainder are established above. 

## Reproduction
Run `python3 check.py | cmp - replay.txt` and `sha256sum -c SHA256SUMS`. The replay verifies exact scale/moment inequalities and the sign of the elementary shear coefficient for kH=4, not a substitute for the analytic Stokes argument. Scope: ideal noisily read phase bits, registered channels, continuum no-slip Stokes, no finite device/noise or manufacturing assertion.
