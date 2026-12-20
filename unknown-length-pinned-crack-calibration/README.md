# An unknown AT2 length is not identifiable from one scan; a second known scale ratio can calibrate it locally

Research note, author checked, not peer reviewed. This contrasts with the [known-length uniqueness theorem](../single-length-pinned-crack-inverse/README.md). The model is the registered infinite-line **damage-only** quadratic AT2 surface term, not a measurement of elastic fracture toughness or a method to physically alter an intrinsic material length.

**Exact ambiguity.** Fix a compact supplied interval 0<λ_-<λ_+<∞ and a positive reference a_0. Every sufficiently small smooth periodic perturbation E of the constant a_0 (small in C^{k+2} for any specified finite k≥1) is the exact pinned scan for a positive periodic C^k weight a_λ for **every λ in that interval**. Thus a full noiseless single scan does not calibrate an unknown length, even near a homogeneous medium and within generous smooth priors. This construction can have genuinely different weights, as shown below.

**Local calibration.** Suppose the first observed curve is E=a_0+ε f with nonconstant fixed smooth f and sufficiently small known-from-curve nonzero ε. At a second supplied relative scale κλ, where κ>0, κ≠1 is known, one nonzero sinusoidal coefficient of the second full scan suffices to identify λ in the supplied compact interval. For the specific first shape f(x)=cos(2πx), one *point* reading of the second scan, at the registered position zero, suffices. The conditioning degrades as |ε|→0. No global two-scan theorem for arbitrary shapes is asserted.

## 1. Construct all candidate weights for a supplied first curve

Set g=1/E. For unknown Q=(λa)² eliminate the difference d of the two half-line impedances using d=λa g'/g and the same Riccati law as in the inverse theorem. The resulting first-order equation is
```
b Q' + K Q = 2,
b=−g g'/2,    K=2g²/λ²+(g')²/2−g g'' .
```
These expressions use the registered physical x coordinate. When the prescribed E is sufficiently small in C² around a_0, K is uniformly strictly positive across the candidate interval. Let X_x(t) be the periodic flow with X_x(0)=x and dX_x/dt=−b(X_x). Then
```
Q_λ(x)=2 ∫_0^∞ exp(−∫_0^t K(X_x(u)) du) dt
```
is positive, periodic, bounded, and satisfies the displayed equation (differentiate along the flow or split the integral at an arbitrary stopping time and use the flow property). For C^k regularity one differentiates with respect to x under the integral: derivatives of the flow up to order k grow at most C exp(C_k∥b∥_(C^k)t), by ordinary differential variational equations, whereas K is bounded below by a fixed positive constant on the given compact interval. Choose the initial C^{k+2} perturbation accordingly small. The needed solution and parameter derivatives depend continuously on the shape and λ; see below for differentiating along a fixed smooth shape. At E constant, Q=(λa_0)² and a_λ=√Q/λ=a_0, so these constructed weights are close to a_0 in C^k.

Now take d=sqrt(Q_λ)g'/g and z_L=E+d/2,z_R=E−d/2; both are positive for small perturbations. The linear equation for Q, together with the ordinary identity E' = −d E/(λa_λ), gives
```
d'=(2a_λ−(2E²+d²/2)/a_λ)/λ.
```
Indeed the equality follows by differentiating d and substituting the equation after multiplication by Q rather than dividing by g' (so critical pins cause no exception). Consequently z_L,z_R satisfy their respective Riccati equations with weight a_λ. Being strictly positive periodic impedances, integrating their logarithmic slopes constructs the appropriate positive decaying solutions on each half-line. The exact half-energy identity gives pinned E=(z_L+z_R)/2, the **prescribed** scan. This proves an actual ambiguity of positive, smooth, registered coefficients, not only ambiguity in the linearized problem.

## 2. Distinct profiles and calibrated second observation

At a_0 the first variation of E_λ in a direction w is the exponential convolution
```
D_a E_λ(w)(x)= (1/λ) ∫_R e^(−2|y−x|/λ) w(y) dy,
```
obtained by differentiating the energy at the homogeneous minimizer. Its multiplier at Fourier index j is `(1+π² λ² j²)^(-1)`. Hence for a fixed smooth f and ε small the family in §1 expands as
```
a_λ(x)=a_0+ε[f(x)−(λ²/4) f''(x)]+O(ε²).
```
This follows by differentiating the exact scan identity and using the nonzero multipliers to identify the coefficient. The remainder is uniform with one λ derivative on the supplied interval: along the fixed smooth shape the cutoff-free flow formula is differentiable in ε and λ at least to this order, by the same exponential stability estimate for the initial-position/parameter derivatives after decreasing the allowed |ε|. Polynomial factors in t from integrating K or differentiating its exponent are harmless; λ stays in the compact positive interval. The forward energy at scale κλ is itself differentiable with uniform parameter bounds by the periodic transfer formula. Therefore in the second scan its j'th nonconstant coefficient is
```
ε f̂(j) (1+π² λ² j²)/(1+π² κ² λ² j²) + O(ε²),
```
with its λ derivative subject to the same remainder. In particular a nonzero mode of f gives different first-curve weights for distinct lengths locally, and indeed across the interval for sufficiently small ε by the derivative of the corresponding coefficient of a_λ. The displayed ratio for the second scan has strictly nonzero derivative with constant sign and bounded away from zero on the fixed candidate interval for each fixed j≠0 and κ≠1. Project its complex coefficient onto the known phase of f̂(j) to get a real scalar monotone in λ for sufficiently small nonzero ε. This identifies λ exactly. For f=cos(2πx), the same ratio is the coefficient of ε at x=0 in the second scan, giving the single-point version. Measurement error η in that calibrated scalar can shift the estimated λ by order η/|ε| in this local family, provided comparison stays in the admitted interval. At ε=0 both scans of a constant weight are constant and carry no information about λ.

## Replay

Run `python3 check.py | cmp - replay.txt`. The replay checks exact rational instances of the Fourier multiplier ratio and its derivative sign; the exact ambiguity is the flow construction, not a fit to numerical curves. A known relative experimental control of the regularization length is an assumption of the mathematical calibration problem, not an established lab protocol.
