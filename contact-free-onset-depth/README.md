# Four spatial modes locate a power-law electrical contrast onset without a contact calibration

Author-side analytical research note, not peer reviewed and not a measured device result. It gives a positive, restricted alternative to [full-profile electrical depth instability](../stratified-depth-log-instability/README.md). Depth-dependent impedance and high-frequency attenuation are classical; compare [Gesztesy–Simon on local spectral depth information](https://arxiv.org/abs/math/9910089) and [the prior modal contact model](../surface-strip-readout/README.md). The increment here is a finite experimentally interpretable sampling pattern with exact cancellation of an unknown uniform series contact, a quantitative physical-depth and onset-order estimate, and explicit priors. It does not settle the electrical-vs-microscopy thickness discrepancy in [Onsager et al.](https://doi.org/10.1002/aelm.202400848).

## 1. Known cover and localized onset

Work at one fixed temporal Laplace band s≥0 or an ordinary fixed harmonic s=iω, with a known constant normal coefficient N and cover tangential coefficient T₀ (positive real conductivities, common scalar nondispersive permittivity). Set q=√(T₀/N), β=Nq on the passive branches. The tangential coefficient equals T₀ exactly up to an unknown physical depth D and then is T₀+λ(ξ) at ξ=z−D≥0, where λ is nonnegative real bounded. Assume 0<D_min≤D≤D_max fixed, and
```
λ(ξ)=a ξ^γ+O(ξ^(γ+α))  for 0≤ξ≤ℓ,
```
with fixed prior ℓ, α>0, a bounded above and away from zero, and unknown γ in a fixed compact subinterval of (0,∞). All class constants are uniform. The earlier exponent-bounds assertion concerns this earliest onset relative to a **calibrated homogeneous cover**, not the midpoint, absolute thickness of an arbitrary graded region, or a layer that starts right at the measurement plane when D_min>0.

For boundary-potential admittance Y(k) at spatial wavenumber k, suppose current-normalized measured impedance is
```
Z(k)=z_c + (k/Y(k))/k
```
where z_c, possibly complex, is unknown but the same at all four spatial modes. If the actual contact is nonlocal, pitch dependent, or applies a different electrode law, this cancellation has not been justified.

## 2. Contact-free estimates from k,2k,4k,8k

Define V(K)=β⁻¹−2K[Z(K)−Z(2K)] and L_j=log|V(2^j k)| for j=0,1,2. This uses four raw spatial modes and cancels z_c exactly, before taking absolute values/logarithms. Put d₁=L₁−L₀ and d₂=L₂−L₁. Then for sufficiently large k,
```
D_hat=−(d₂−d₁)/(2 k Re q),      γ_hat=(d₂−2 d₁)/log 2 ,
|D_hat−D|=O(k^(-1-b)),           |γ_hat−γ|=O(k^(-b)),
b=min(α, γ_min)>0.
```
The contact-independent complex constant factor also cancels. For each raw Z measured with arbitrary absolute complex error ≤ε, taking k equal to a suitable positive constant times log(1/ε) yields the same orders in log(1/ε) for small ε. One sufficient constant is 1/(16 D_max Re q). The weakest of the three transformed signals is at mode 4k and has size at least c k^(-γ_max)exp(−8 k D_max Re q), while its absolute computed error is at most 16kε. Thus relative error is o(k^-b) at that choice. Finite k specifications, detection limits and whether such spatial modes can be produced are separate from this mathematical scaling. No minimax lower for the depth/onset task is claimed.

## 3. Why the exponential and power factors both appear

At D normalize the deep-region decaying solution to one. Write A(k)=Y_deep(k)/k−β. The Wronskian identity against the homogeneous half-space solution gives A(k)=k∫₀^∞ λ(ξ)u_k(ξ)e^(−kqξ)dξ. For real or complex passive coefficients here, Re((T₀+λ)/N) is bounded below. In scaled coordinate x=kξ the solution U_k satisfies U_k(0)=1 and |U_k(x)|≤e^(−c x), by applying the scalar comparison to (|U_k|²)''≥2 inf Re((T₀+λ)/N)|U_k|². The constant-coefficient Dirichlet Green function for −∂²+q² has kernel [e^(−q|x−y|)−e^(−q(x+y))]/(2q). Thus
```
U_k(x)−exp(−qx) = −∫ G_q(x,y)[λ(y/k)/N] U_k(y)dy .
```
The bound λ(y/k)≤C k^(-γ)y^γ holds globally after enlarging the constant (use total boundedness beyond ℓ). Upon replacing U_k by e^(−qx) in the Wronskian integral, the absolute error is O(k^(-2γ)): bound the double integral by polynomial weights times e^(−c(x+y))e^(−Re q |x−y|). The local power expansion under the remaining explicit Laplace transform gives
```
A(k) = [a Γ(γ+1)/(2q)^(γ+1)] k^(−γ) [1+O(k^(-b))].
```
The remote ξ>ℓ tail is exponentially small. All complex powers here use the passive right-half-plane branch. The nonzero amplitude is separated from zero for the fixed compact priors.

The reflection amplitude at D is R(k)=A(k)/(2β+A(k)). On propagation through the known cover, put B=R(k)e^(−2kqD). The normalized surface impedance is β⁻¹(1−B)/(1+B), with defect d(k)=2B/[β(1+B)]. Consequently the raw contact-canceled signal is V(k)=2d(k)−d(2k). The ratio d(2k)/d(k) is exponentially small uniformly under D≥D_min, yielding
```
log|V(k)| = const − 2 k D Re q − γ log k + O(k^(-b)).
```
Two successive logarithmic ratios give the formulas above. The uniform positive D_min is what ensures that the second signal is negligible here; the formula is not asserted at zero cover thickness. A separately prescribed abrupt step (γ=0, a>0) has the same estimator structure with a constant limiting reflection from √[N(T₀+a)]; the Wronskian difference against that constant medium is O(k^-α). This abrupt variant is not uniform across γ→0 and should not be merged with the gradual prior.

## Reproduction

Run `python3 check.py | cmp - replay.txt`. It simulates one gradual power-profile and a complex, pitch-independent contact by a finite layer approximation at two resolutions. Its depth and onset exponent trends are **illustrations**, not interval certificates, experiments, or evidence of manufacturing tolerance; the uniform estimates above do not depend on that computation.
