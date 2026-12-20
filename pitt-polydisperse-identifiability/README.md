# What a spherical PITT transient determines when particle sizes vary

Analytic note and synthetic replay, author self-check. [Li et al. (2012)](https://doi.org/10.1016/j.electacta.2012.04.050) extend spherical PITT to finite interface kinetics for identical spheres, and [Malifarge, Delobel and Delacourt's PITT guidelines](https://doi.org/10.1149/2.1591714jes) explicitly analyze size-distribution and porous-electrode effects. [The multi-scale parameterization study](https://doi.org/10.1149/1945-7111/ab9050) separately stresses electrochemically accessible area. This note considers an **ideal Dirichlet** small-signal step: independent spherical particles, common equilibrium concentration step in each, no surface resistance, electrolyte depletion, stress coupling or change of phase. Equal capacity per solid volume is assumed for the volume weighting; if it fails, the electrical data weight capacity rather than geometric volume, and the area calibration below changes. No battery measurement is included.

## Exact identifiable distribution, not an independent diffusivity

For a sphere of radius R and diffusivity D write ν=D/R². Its normalized **remaining deficit** after the step is
```
Q_ν(t)= (6/π²) Σ_(n≥1) exp(−π² n² ν t)/n² .
```
The radial heat equation reduces to the ordinary sine heat equation for r times the deficit in a sphere with fixed boundary concentration; integrating the sine series back over the sphere gives these nonnegative coefficients. Let P be the normalized active-volume distribution of ν. The measured normalized deficit Q(t) is ∫Q_ν(t)dP(ν); equivalently normalized current is −Q'(t).

Even for an arbitrary positive distribution of particles, exact Q determines P. Let F(s)=∫exp(−sν)dP(ν) on the positive axis. Then
```
(π²/6) Q(s/π²)=F(s)+T F(s),
(TF)(s)=Σ_(n≥2) F(n²s)/n² .
```
On bounded functions of s≥s0>0, ||T||∞≤π²/6−1<1. Thus the Neumann inverse is explicit, uniformly convergent, and magnifies sup error at most by (π²/6)/(2−π²/6). It recovers the Laplace transform on every half-line where the corresponding late-time data are accessible, and uniqueness of the Laplace transform gives P. This *intermediate* stability statement is not a stable inversion of the particle distribution from the approximate Laplace transform. If knowing ν≥ν_min>0, replacing truly unavailable data Q(t) beyond t_max by zero adds at most exp(−π² ν_min t_max) to data sup error there (relative to normalized deficit). Exact data on any open time interval also imply uniqueness by analytic continuation on Re(t)>0, not a claim of robust continuation.

For common D, changing every radius to aR and D to a²D preserves P and hence the full normalized current curve. The absolute current is also the same if the total accessible capacity is matched separately by changing the particle number measure. Therefore knowing only the transient and total capacity does not determine D or the physical size scale. Independent observations can break the symmetry.

## One independently measured area moment and two early-time charge readings

Let m_{1/2}=E_P sqrt(ν), m_1=E_P ν. If common D is valid and all particle surface area is electrochemically available, the accessible area per active volume A/V = 3 E_vol (1/R). Therefore
```
D = [3 m_{1/2}/(A/V)]² .
```
The moment need not be recovered by solving for the distribution. Write U=1−Q, and assume a known finite ν_max. The Jacobi/Poisson identity for the Gaussian sum in −Q' gives
```
U(t) = A0 sqrt(t) − 3 m_1 t + Rem(t),
A0=6 m_{1/2}/sqrt(π),
0≤Rem(t)≤ 2 A0 sqrt(t) E_t,
E_t = exp(−1/(ν_max t))/(1−exp(−1/(ν_max t))) .
```
In detail 6ν Σ_(n≥1) exp(−π²ν n² t)=3sqrt(ν)/(sqrt(πt))−3ν+(6sqrt(ν)/sqrt(πt))Σ_(m≥1)exp(−m²/(νt)). Integrate and bound the last sum above by E_t, using monotonicity and m²≥m. Thus with two observed charges at t,4t the estimate Ahat=(4U_obs(t)−U_obs(4t))/(2sqrt(t)) cancels the unknown order-t term. If absolute normalized charge error at each time is at most ε,
```
|Ahat−A0| ≤ A0(4 E_t+2 E_(4t)) + 5ε/(2sqrt(t)).
```
If κ=4E_t+2E_(4t)<1, rearrange the error as the explicit interval
```
max(0,(Ahat−5ε/(2sqrt(t)))/(1+κ)) ≤ A0
 ≤ (Ahat+5ε/(2sqrt(t)))/(1−κ).
```
Combine positive area calibration bounds by monotone division and squaring. A known prior bound ν_max can be conservative (e.g. from D_max and R_min); exact infinitesimal time, a noiseless current derivative, and knowledge of the individual radii or m_1 are not needed for this bound. Monotonic E_t also makes explicit the choice between going earlier (less asymptotic bias) and integrating longer (less normalized charge error after division by sqrt(t)). The proof does not cover finite interface kinetics; at very early times a finite Robin reaction can remove the Dirichlet sqrt(t) response entirely.

With particle-dependent D the same calibrated quantity is the **square of the accessible-area-weighted mean of sqrt(D)**, not an individual material constant or an unweighted mean. Nonuniqueness persists even with A/V: for two equal-volume groups with ν=1,4, choose inverse radii (1,1) versus (3/4,5/4). They have exactly equal inverse-radius mean, all identical transient data, and different D values. Declaring an effective fitted D without the uniform-material and accessible-area assumptions would over-interpret the measurement.

## Replay

`python3 check.py | cmp - replay.txt` verifies the short-time bound for an exact-model two-size population with exponentially resolved tails and replays both inverse moment calibration and exact geometric/heterogeneity aliases. Values are synthetic normalized charges, not an estimate for a real electrode.
