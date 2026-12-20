# Two-tone spinodal readouts identify composition-dependent gradient energy beyond linear dispersion

Research draft, author checked; no independent review or experiment.

[Zhao et al., Learning the Physics of Pattern Formation from Images](https://web.mit.edu/braatzgroup/Zhao_PhysRevLett_2020.pdf) recover constitutive functions from simulated phase-field images. [Brunk–Egger–Habrich (2023)](https://doi.org/10.1088/1361-6420/acca44) analyze uniqueness and regularization in Cahn–Hilliard with a constant gradient-energy coefficient. We target a different structural ambiguity when **both** mobility and the square-gradient coefficient are functions of composition, and give explicit prepared harmonics that separate them without differentiating a noisy dispersion curve in composition. This is a controlled conserved scalar continuum perturbation, not a method for resolving every unknown coefficient from an arbitrary microscope movie.

## Model and exact linear gauge

On the 1D 2π-periodic line let M(c), κ(c)>0 be smooth, with free energy ∫[f(c)+κ(c)c_x²/2] dx. The variational chemical potential and dynamics are
```
μ=f'(c)−κ(c)c_xx−κ'(c)c_x²/2,       c_t=∂_x(M(c) ∂_x μ).
```
At a composition m and wave number k, the exactly linearized growth rate is −B(m) k²−A(m) k⁴, with A=Mκ and B=M f''. Hence two wave numbers identify A,B at that composition. Even if one measures every composition and wave number, arbitrary positive function λ(c) multiplying κ and f'' and dividing M leaves all dispersion curves identical. Changing f'' integrates to a well-defined new f up to affine terms. This is a functional ambiguity, much larger than the global time–energy factor when κ is known up to a constant. It is a genuine inverse issue even for linearly stable compositions; negative B in the spinodal region is not required to take the measurements in principle.

## Quadratic two-tone reconstruction

For c(x,0)=m+ε u(x), expand the initial derivative in ε. The flux simplifies exactly as
```
M μ_x = B(c)c_x − A(c)c_xxx − 2G(c)c_x c_xx − H(c)c_x³,
G=Mκ',  H=Mκ''/2 .
```
The coefficient of ε² in c_t is
```
(B'/2)(u²)_xx − A'∂_x(u u_xxx) − G (u_x²)_xx ,
```
with coefficients evaluated at m. In particular one single-tone second harmonic reads only A'+2G along with B'. Prepare instead u=cos x+cos(4x). At quadratic order let y_j be the cosine coefficient of the initial response at j. Self-harmonics j=2,8 and mixed j=5 read exactly
```
y₂ = −B'−(A'+2G)
y₈ = −16 B'−256(A'+2G)
y₅ = −25 B'/2−325(A'+2G)/2+225 G .
```
The first two isolate B' and A'+2G; the cross channel's coefficient 225 for G is nonzero, so all B',A',G are identified. No difference quotient across compositions is needed to extract G. At each m the original channels k=1,4 recover A and B linearly. On a connected concentration interval with positive A, κ follows from
```
ln κ(c) = ln κ(c_ref) + ∫_(c_ref)^c (G/A)(v)dv,
M=A/κ,   f''=B/M.
```
One independent absolute calibration κ(c_ref) fixes the remaining constant scale; affine terms of f are invisible to the closed conserved dynamics. Under uniform A>0 and bounds, errors in A,B,G propagate through this ordinary integral and divisions with finite Lipschitz constants on a compact concentration interval. The independently recovered local B',A' can be integrated and compared to differences of the corresponding linear curves, giving a consistency check without taking an extra noisy numerical derivative of those curves.

## Finite perturbations and readout limitations

With smooth enough constitutive functions one can use initial states m±εu. The antisymmetric difference divided by 2ε extracts the linear coefficient with bias O(ε²), and the symmetric sum minus the homogeneous readout divided by 2ε² extracts the quadratic term also with bias O(ε²). For deterministic uniform error δ on the initial time-derivative Fourier readouts, the latter error is O(ε²+δ/ε²) and the former is no worse at ε≍δ^(1/4). This yields O(sqrt δ) error in the derived quantities, an upper bound and not a minimax claim for a broader experimental family. Without initial derivative measurements, one must estimate them or specify a sufficiently short startup law: if the calibrated even-in-amplitude coefficient, divided by ε², has bounded first time-derivative variation uniformly in ε, then a finite-time quotient at T adds O(T) bias with measurement error O(δ/(Tε²)). The corresponding O(δ^(1/3)) upper construction uses T≈ε²≈δ^(1/3). The needed time regularity/calibration is an additional assumption, not inferred from an arbitrary far-from-equilibrium movie.

All coefficient names refer to the scalar variational square-gradient model above: eliminating the κ' term in μ would change the physical interpretation of the quadratic coefficient. The space is periodic; no flux at boundaries or independent optical-transfer errors are controlled. Preparation of amplitude, mean composition, wavenumbers and absolute time is assumed, and no observed instrument is claimed to achieve it.

Run `python3 check.py | cmp - replay.txt` using SymPy. It checks the exact Fourier multipliers of the two-tone construction, not a fitted dataset. No journal tier or priority is asserted.
