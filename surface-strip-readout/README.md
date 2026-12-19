# Recovering a spatial admittance mode from alternating current strips

**Research note, author self-check, not independently reviewed.** Companion to the [single-layer modal inverse](https://github.com/SHIN09-git/microstructure-transport-limits/blob/b0b35fdf3d3aac9e961e6597521b60152573b92d/surface-admittance-depth/README.md). This is a continuum boundary-protocol theorem. It assumes a *prescribed current-density field* and spatial voltage-weighted voltage averages, not equipotential metal strip electrodes with unknown gaps, finite contact networks, or a laboratory validation. Trigonometric pattern synthesis and relative continuum reconstruction from electrode data are prior work; compare [Kerner et al.](https://doi.org/10.1088/0967-3334/22/1/305), [Hyvönen et al.](https://doi.org/10.1007/s00211-020-01170-8), and the layered Fourier forward model [here](https://pmc.ncbi.nlm.nih.gov/articles/PMC2722942/).

## 1. Exact scalar data and an alias bound

Let the laterally translation-invariant half-space have z-dependent, complex tangential and normal coefficients with real parts ≥σ*>0. For each spatial mode s>0 write F(s)=s/Y(s) for normalized material impedance. The energy flux identity gives Re Y(s)≥σ*s for unit Dirichlet amplitude: integrate σ*(|v'|²+s²|v|²), which is at least σ*s |v(0)|² by completing the derivative square. Thus |F(s)|≤1/σ*. This applies to arbitrary admissible depth stratification, not just the single layer.

At fixed temporal excitation, impose g=sign(cos(kx)) as normalized real spatial *current density*. Let C_k(θ) be the spatial mean of the complex response voltage against g shifted by θ/k. In addition to the material response, allow an unknown, spatially uniform complex contact impedance z_c in the local voltage law voltage_above=voltage_material+z_c g. There is no material-dependent lateral transport in that contact law. Parseval and the Fourier series of the square wave give
`
C_k(θ) = z_c R(θ) + [8/(π² k)] Σ_{n odd ≥1} F(nk) cos(nθ)/n³ ,
R(θ) = 1 − 2 dist(θ,2πZ)/π .
`
In particular the sum is absolutely convergent. This is a current-driven protocol; imposing a discontinuous square Dirichlet voltage in an ideal continuum instead can have divergent energy (already for a homogeneous half-space, where Y(s) is proportional to s).

Take even M≥4, phases θ_j=2πj/M, and estimate
`
Fhat(k)=(π² k/8)(2/M) Σ_j cos(θ_j)[C_k^obs(θ_j)−z_cal R(θ_j)].
`
The DFT relation retains exactly n≡±1 mod M, each with coefficient one, and the fundamental n=1 is not double-counted. If every scalar observation has complex error ≤ε and |z_cal−z_c|≤η, then
`
|Fhat(k)−F(k)| ≤ T_3(M)/σ* + k[1+T_2(M)]η + (π² k/8)√2 ε,
T_p(M)=ζ(p)[(M−1)^(-p)+M^(-p)] .
`
The material alias tail is bounded by summing ((l M−1)^−3+(l M+1)^−3) over l≥1. Apply the same alias rule to R(θ)=[8/π²]Σ_{odd}cos(nθ)/n² for the contact term. The noise factor uses (2/M)Σ|cos θ_j|≤√2 by Cauchy–Schwarz. Known contact impedance therefore gives an O(M^-3) alias term; uncalibrated contact has a distinct leading term and cannot be hidden in the material alias estimate. The constants are not asserted optimal, and phase or pattern-placement errors are not covered.

With calibrated contact and *no phase shifts*, write H(k)=(π² k/8)[C_k(0)−z_c]. One also has
`
F(k)=Σ_{n odd} μ(n) H(nk)/n³,
`
where μ is the ordinary arithmetic Möbius function. Absolute convergence follows from the energy bound and Σn^-3<∞; grouping by the product of the two odd summation indices leaves divisor sum Σ_{n|d} μ(n), zero except at d=1. Truncation to n≤N incurs at most ζ(3)/(2σ* N²) material tail error. Unscaled C observations with a uniform ε error and η contact error contribute at most (π² k/8)ζ(2)(ε+η), since normalization at nk is multiplied by n^-3. This alternative needs new current pitches instead of phase-shifted averages; it does not claim that one protocol is experimentally cheaper.

## 2. Calibrating a spatially uniform series contact

With arbitrary admissible stratification, |C_K(0)−z_c|≤[8 ζ(3)/(π² K σ*)] from the bound above, so a high-pitch-wave-number reading can bound the contact constant without a model, at rate O(K^-1). If the model has a single layer and a known positive lower bound a0 on Re d, two high-wavenumber readings give faster calibration:
`
z_cal=2 C^obs_{2K}(0)−C^obs_K(0).
|z_cal−z_c| ≤ [2/(K σ*)][r/(1−r)+r²/(1−r²)] + 3 ε_high,    r=e^(−2K a0).
`
Here each of the two high-wave-number readings has complex error ≤ε_high. In the modal formula F(s)=κ^-1(1−A e^(−2sd))/(1+A e^(−2sd)), subtract κ^-1 and use |A|<1 and |κ|≥σ*. The leading material contribution to C_K(0) is a constant over K, proportional to κ^-1/K; the combination cancels it. The residual terms are bounded using [8/π²]Σ_{odd}1/n³≤[8/π²]Σ_{odd}1/n²=1. The a0 prior must be given independently; high-K electrical geometry, changing contact, and noise can limit the gain. Only the local uniform series law makes this a valid calibration.

Once disks for F(k),F(2k) avoid zero, propagate them through the rational inverse in the first note with the ordinary complex disk operations. This is a conditional estimation route, not a uniform physical-parameter recovery result. If any inversion denominator or possible phase branch cannot be certified, report an unresolved interval rather than selecting the nearest nominal parameter.

## Replay

From this directory run `awk '/^```python$/{p=1;next} /^```$/{if(p)exit} p' README.md | python3 -`. Standard library. The numerical check truncates the synthetic forward series at 4001; the analytic bounds do not use that truncation. No empirical noise model or physical electrode size is inferred.

```python
from cmath import sqrt, exp
from math import cos, pi

def Fmodel(k):
    T,N=17+6j,4+6j
    K,q=N*sqrt(T/N),sqrt(T/N)
    B=12+6j
    A=(B-K)/(B+K)
    x=A*exp(-2*k*q)
    return (1-x)/(1+x)/K

ztrue=0.03+0.01j
sigma=4
a0=1
def C(k,theta):
    # Contact correlation exact; harmonics of material readout evaluated to n=4001.
    t=abs((theta+pi)%(2*pi)-pi)
    out=sum(Fmodel(n*k)*cos(n*theta)/n**3 for n in range(1,4002,2))
    return ztrue*(1-2*t/pi)+8*out/(pi*pi*k)
def cal(K):
    return 2*C(2*K,0)-C(K,0)
def Ez(K):
    r=exp(-2*K*a0).real
    return 2/(K*sigma)*(r/(1-r)+r*r/(1-r*r))
def sample(k,M,K):
    zc=cal(K)
    theta=[2*pi*j/M for j in range(M)]
    r=[(C(k,t)-zc*(1-2*abs((t+pi)%(2*pi)-pi)/pi))*pi*pi*k/8 for t in theta]
    return 2/M*sum(v*cos(t) for v,t in zip(r,theta))
def bound(k,M,K):
    t3=1.25*((M-1)**(-3)+M**(-3))
    t2=1.65*((M-1)**(-2)+M**(-2))
    return t3/sigma+(1+t2)*k*Ez(K)
for K in [2,3,5]:
    assert abs(cal(K)-ztrue)<Ez(K)
    print('K',K,'contact err',round(abs(cal(K)-ztrue),9),'envelope',round(Ez(K),9))
for k in [.3,.6]:
    for M in [4,8,16,32]:
        x=sample(k,M,3)
        err=abs(x-Fmodel(k))
        B=bound(k,M,3)
        assert err<B, (k,M,err,B)
        print('k,M',k,M,'mode err',round(err,9),'envelope',round(B,9))
print('synthetic square-strip mode estimates within analytic envelopes')
```
