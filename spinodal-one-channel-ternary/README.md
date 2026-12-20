# One imaged constituent is sufficient in a ternary phase-field inverse with three wavelengths

Research draft, author checked; no independent review or experiment.

The [multicomponent linear-response inverse](https://github.com/SHIN09-git/microstructure-transport-limits/tree/d541b8041cc07bf3bc09049df094297fec4bed4e/spinodal-multicomponent-linear-inverse) needs the species-response matrix at two wavenumbers. For two independent concentrations (three-component mixtures), a single calibrated output suffices if both independent input composition perturbations can be prepared. Three fixed distinct spatial wave numbers provide the uniform identifiability that two cannot guarantee. Two finite snapshots per wavelength replace a temporal derivative. This result is for the ideal linear-response experiment, not a generic two-dimensional image-segmentation or ternary calibration claim.

## Exact finite-time row recovery

At one homogeneous composition and s=|k|²>0 the linear generator is L_s=−s(B+sA), where A=MK, B=MH, with M SPD, K SPD and H symmetric. M and the calibrated independent component coordinates may depend on composition, but are fixed during each linearization. After small-input extrapolation, preparations of the two coordinate input vectors and one output ℓᵀ=(1,0) yield the rows
```
r₀=ℓᵀ,        r₁=ℓᵀ exp(T L_s),       r₂=ℓᵀ exp(2T L_s)
```
at known T>0 (r₀ is already known; read both preparations at T and 2T). If the two-row matrix O=(r₀;r₁) is invertible, then
```
E=exp(T L_s)=O⁻¹ (r₁;r₂).
```
The generator is similar to a real symmetric matrix by the mobility symmetrization, so its exponential is diagonalizable with positive real spectrum and L_s=(log E)/T using its principal real logarithm. In particular a degenerate positive exponential eigenvalue does not introduce a second real-spectrum diagonalizable logarithm: commuting with E restricts to its eigenspaces, and all eigenvalues of the logarithm on such a subspace must be the same real logarithm. A known calibrated linear readout other than e₁ is handled by a fixed invertible species-coordinate basis change.

For a two-by-two real-spectrum generator, E_12=(L_s)_12 times the positive divided difference of exp(T·) at its two eigenvalues, with continuous limit T exp(T·) at equality (Cayley–Hamilton). Thus O is singular exactly when (B+sA)_12 vanishes. Under the preceding paper's irreducibility assumption A_12 and B_12 cannot both vanish: that would make ℓ a common left eigenvector, and through the common symmetrization its transformed line would be shared by the two symmetric matrices. The affine expression in s has at most one root. Pick **any three distinct positive** wave-number squares and use the two with invertible O to recover A,B. Under the earlier Hessian rank and domain assumptions this then identifies the constitutive matrices and free-energy Hessian up to their global calibration. There is no need to know before the experiment which of the three wavelengths is blind. If irreducibility is uniformly separated, at least two row determinants are uniformly nonzero on a fixed compact coefficient class: two nearby zeros of the same bounded affine expression would force its two coefficients small, and the divided-difference factor is bounded below for bounded generator spectrum and fixed T.

On such a class the finite-time inversion is locally Lipschitz in **feasible** signed rows, including repeated eigenvalues, because matrix inversion is stable with the row gap and the principal log is analytic on a neighborhood of positive-spectrum matrices. A noisy row tuple need not itself define a physical invertible propagator; compare two feasible tuples fitted to the data. Choose the two jointly well-observed wavelengths for one model; small enough errors retain their gap for the other. If the signed rows are directly measured by finite ± preparations, convergence to the linear rows in amplitude is another assumption (smooth finite-time response and central differencing, or available true linear derivatives). This is not a guarantee about very late samples, high attenuation, noise amplification from poorly conditioned inputs, or only a signless scattering intensity.

## Necessity of a third fixed wavelength in the worst case

For any two prespecified squares s₁<s₂, let C_s=B+sA. At those two squares set
```
C_(s₁)=diag(1,b), b∈[2,3],    C_(s₂)=[[L,1],[1,L]]
```
with L sufficiently large. Then A=(C_(s₂)−C_(s₁))/(s₂−s₁) is SPD, B=C_(s₁)−s₁A is invertible and symmetric, M=I, K=A, and H=B is a constant Hessian of a quadratic free energy. The pair is irreducible: its two pencil values cannot share a common line because one is diagonal with distinct entries and the other has a nonzero off-diagonal. In the first wavelength e₁ᵀ exp(−t s₁ C_(s₁)) is independent of b at all t; in the second the whole generator is independent of b. Changing b changes A,B, not just global scale. Even complete exact scalar histories for arbitrary prepared input vectors at these two fixed wavelengths therefore cannot guarantee the inverse. The statement is about a fixed two-wavelength design, not an exclusion of every adaptive strategy.

## Different situation with three independent concentrations

For d output-state dimensions, the analogous row method uses O=(ℓ;ℓE;…;ℓE^(d−1)) and one extra shifted row, whenever it has full rank. Irreducibility of a symmetric pencil need not guarantee **single-wavelength** observability for d≥3. For instance with ℓ=e₁ and M=I take
```
A=[[3,1,0],[1,2,0],[0,0,2]],   B=[[4,0,1],[0,1,0],[1,0,1]].
```
They have no common eigenvector (hence no proper common invariant subspace in real dimension three), A is SPD, and B is a valid invertible Hessian. Yet every A+sB has the invisible eigenvector (0,−s,1) with eigenvalue 2+s. The blind vector changes with wavelength. This example only blocks applying the full-rank row inversion individually; it does not prove that the unknown pencil cannot be recovered by combining partial observations across many wavelengths. Do not extrapolate the ternary count to arbitrary component number.

Run `python3 check.py | cmp - replay.txt` with SymPy for exact finite-row recovery and the persistent blind-pencil example. Assumptions include full input preparation, one signed composition readout, closed conserved scalar-gradient constitutive class and known absolute times. No microscope experiment or journal tier is asserted.
