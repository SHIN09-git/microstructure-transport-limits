# When a hyperbolic heat impedance is exactly mimicked by a passive diffusive model

Research note, author checked, not peer reviewed. [Zenji et al.](https://doi.org/10.1038/s43246-024-00572-7) investigate Fourier versus non-Fourier heat transport with ultrabroad-band thermoreflectance. We study an idealized discrimination question: can one calibrated, *collocated lateral Fourier mode* of a homogeneous Maxwell–Cattaneo half-space have exactly the same port response as a positive relaxation spectrum of a classical passive diffusive system? This is a half-space with heat-flux input and temperature output at the same mode and surface, not a fit to their truncated-Lévy or multilayer thermoreflectance measurements.

Let k>0 be conductivity, C>0 volumetric heat capacity, τ>0 relaxation time, s Laplace frequency and ξ a lateral wave number. Define
```
p=τs,   a=(k τ/C) ξ²,   R∞=sqrt(τ/(k C)).
```
For inward heat flux on the half-space, the normalized surface impedance is
```
Z_a(p) = (1+p)/sqrt(p²+p+a).
```
Exactly the modes **a≤1/4** admit an additive nonnegative constant plus a positive Stieltjes relaxation spectrum. For **a>1/4** the mode cannot be reproduced by any passive self-adjoint Fourier/RC port of that class, even with unknown positive contact resistance. Moreover the zero lateral mode is exactly reproducible by a positive contact resistance in series with an explicit infinite ordinary RC heat ladder. This is a structural distinction, not a claim about experimental resolution.

## 1. Forward model and the passive comparison class

The constitutive and balance equations at zero initial state are
```
(1+τs) q=−k ∇T,        C s T + div q=0.
```
For the lateral mode the decaying normal solution has exponent sqrt(ξ²+(C/k)s(1+τs)), chosen with positive real part in the right half-plane. Its normal surface flux is k/(1+τs) times that exponent times the temperature, yielding R∞ Z_a. Every collocated self-adjoint passive diffusive port of form
```
R + <b,(p I+A)^(-1)b>,   A≥0 self-adjoint,    R≥0,
```
has a positive representation R+∫ dμ(t)/(p+t) by the spectral theorem (allow a form-bounded boundary coupling b, in which case the positive measure has the usual ∫dμ/(1+t)<∞ condition). A finite network follows by eliminating its positive capacitance metric; an infinite passive ladder or appropriate heat operator uses the same spectral form. This comparison does not include arbitrary noncollocated optical transfer functions or active, delayed, or other hidden dynamics.

## 2. Positive spectrum below threshold, exact obstruction above

If a≤1/4 put
```
t_-=(1−sqrt(1−4a))/2,       t_+=(1+sqrt(1−4a))/2 .
```
For distinct endpoints the arcsine Cauchy identity gives
```
Z_a(p)=1+∫_(t_-)^(t_+) [(1−t)/(π sqrt((t−t_-)(t_+−t)))] dt/(p+t).
```
Verify the identity by putting t=(t_-+t_+)/2+(t_+−t_-)(cos θ)/2, integrating the basic arcsine transform 1/sqrt((p+t_-)(p+t_+)), and writing (1−t)/(p+t)=(1+p)/(p+t)−1. The density is nonnegative because both endpoints lie in [0,1]. At a=1/4 the measure is instead a point mass of weight 1/2 at t=1/2. This constructs a positive spectrum for each single mode. It does not assert one common scalar depth profile can realize all a simultaneously.

If a>1/4 the two singularities of the square root are the nonreal points −1/2±i sqrt(a−1/4), neither canceled by the numerator. A Stieltjes transform has an analytic extension to the whole plane off the nonpositive real axis. Equality on an exact open frequency interval in the accessible analytic region would imply equality near the right half-plane and continuation towards a nonreal branch point, a contradiction. Equivalently the single-mode passive threshold is |ξ|≤1/(2 sqrt((k/C)τ)).

## 3. A concrete diffusive analog at zero lateral wave number

Normalize the a=0 response by subtracting the constant one. Its residual U=sqrt(1+1/p)−1 obeys
```
U = 1/[2p + 1/(2+U)].
```
This is the driving-point impedance of an infinite ordinary RC ladder starting with a shunt capacitance 2 and then a series resistance 2 before each next identical stage. For each real p>0, iteration of the map on nonnegative tails converges to the unique positive fixed point: its derivative is bounded by (1+4p)^(-2)<1. Adding a unit series contact resistance reproduces the full Z_0. Equality then holds on their common analytic domain. In dimensional units the contact resistance is R∞, each series resistance is 2R∞ and each shunt capacitance is 2τ/R∞. Thus a passive discretized diffusion model and a hyperbolic half-space give identical *surface readout* at zero lateral wave number; this need not survive a buried sensor, another loading geometry, or a hard prior insisting on bounded classical profiles at a specified depth.

## Replay

Run `python3 check.py | cmp - replay.txt`. It verifies the rational ladder recursion, normalization thresholds, and arcsine moment constraints using substitutions and exact identities. It is not a reconstruction of the cited experiments.
