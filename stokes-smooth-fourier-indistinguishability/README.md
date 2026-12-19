# Smooth periodic pores indistinguishable by low phase modes but not by permeability

An author-self-checked periodic Stokes construction, not peer reviewed or a measured specimen. A complement to the [finite one-sided Fourier upper](../stokes-fourier-gram-upper/README.md): this is an observation obstruction, not the upper method's own discretization bias. For wall-roughness perturbations and their mean flow effects see [Parfenyev et al. and their references](https://doi.org/10.1017/jfm.2018.1021) and [Bizzarri et al.'s related sinusoidal-wall setting](https://www.witpress.com/elibrary/wit-transactions-on-engineering-sciences/36/138). We do not claim that the sinusoidal second-order correction itself is novel. Our focus is an exact observation match, fixed geometric regularity, and explicit certified permeability separation.

## 1. What is observed

In the volume-one torus take pores invariant along x, with cross-section a cos(my)<z<H, H=1/2. Use a periodic z-cell containing the entire slit away from its seams. For each positive integer N take k=2πN and choose the **same** a=1/(10⁴ k²) for m=k and m=2k. Both phases are connected, with x and y winding; neither is asserted to wind in z. Both have porosity H, with periodic boundary-interface reach at least 1/8 in this normalization. Indeed the opposite boundaries and lifts are separated by at least 1/2−a. Within one lift of the corrugated graph its height has second derivative bounded by 4/10⁴; Taylor's formula shows for its unit normal n at p, |n·(q−p)|≤(4/10⁴)|q−p|²/2. An equal-distance pair of nearest points at distances <1/8 would have separation <1/4 and obey that same-lift inequality, contradicting the equal-distance identity |q−p|²=2(v−p)·(q−p). The flat interface gives the same conclusion. This proves the stated reach directly for the periodically lifted interface, and does not ask the reader to infer a minimum feature size from porosity.

The two indicator Fourier data sets match exactly for **all** integer frequency triples with |n_y|<N, with n_x and n_z unrestricted. At fixed z, the y-periods are 1/N and 1/(2N), which kill all these nonzero y-frequencies; the zero-frequency fractions agree because cos(2πNy) and cos(4πNy) have the same distribution under uniform y. This is equality of registered linear phase Fourier observations, not of all autocorrelations, and not equality of samples taken at arbitrary resolved positions.

Nevertheless for axial x forcing, unit viscosity and unit cell size, the two permeability coefficients obey
```
a² H² k / 16 < K_xx(k,a) − K_xx(2k,a) < a² H² k / 4 .
```
In particular the worst uncertainty from those specified modes among this regular class is at least of order N⁻³. The stronger Fourier Gram hierarchy upper for a fixed shape has a different rate and purpose; we claim no matching minimax upper or instrumentation limit.

## 2. Certified small-amplitude expansion with varying frequency

By x-invariance the solution to unit x forcing is unidirectional; its x-velocity is the periodic section torsion function w satisfying −Δw=1 and zero boundary values on both walls. Its section integral equals K_xx. For m=k or 2k write c(y)=cos(my), S_m(z)=sinh(m(H−z))/sinh(mH), and B=(1−Hm coth(mH))/2. On a vertical neighborhood that includes the shifted wall, take
```
w0 = z(H−z)/2,
w1 = −H c(y) S_m(z)/2,
w2 = B[(1−z/H)+cos(2my) S_(2m)(z)]/2.
```
The trial W=w0+a w1+a²w2 solves the inhomogeneous PDE exactly and vanishes at the upper wall. On the true lower wall the order-a terms cancel and the order-a² terms cancel because w2(y,0)=B c². When mH≥3 and 2ma<1/10, the hyperbolic addition formula and coth(mH)≤2 give |S_m|≤6, |S_m'|≤6m on |z|≤a (and the analogous estimates for 2m). Then |w1''|≤3Hm², |w2'|≤10Hm², |w1'|≤3Hm and |w2|≤5Hm there (primes are z derivatives). Taylor and the maximum principle give |w−W|≤12Hm²a³ in the actual pore.

The integral of W from z=0 to H, then in y, is H³/12+a²H(1−Hm coth(mH))/8. Subtract the signed integral between 0 and a c(y) to reach the actual domain. Its mean is −H a²/8 up to error ≤3H²m²a³, by integrating w0 exactly and using the just-stated derivative bounds. The exact pore section has area H, so replacing W by w adds error ≤12H²m²a³. Taking the looser bound 32H²m²a³ yields
```
K_xx(m,a) = H³/12 + a² [H/4−H² m coth(mH)/8] + R,
|R| ≤ 32H²m² a³ .
```
Subtracting the two expansions gives main difference a²H² k tanh(kH)/8, since 2 coth(2t)−coth(t)=tanh(t). The total remainder is ≤160H²k²a³; k≥2π>6, tanh(kH)>0.9, and 160ak≤160/60000 prove the claimed strict inequalities. Thus the expansion is uniform in the frequency-amplitude scaling used by the pair, not an unquantified Taylor limit at fixed m.

## Reproduction and use

Run `python3 check.py | cmp - replay.txt`. The checker verifies conservative rational endpoints in the uniform estimates; it does not solve the physical experiment or treat tabulated simulation residuals as proof. The old prescribed finite statistical history results in this repository concern different conductivity/Knudsen mechanisms and are not used here.
