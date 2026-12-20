# Sharp logarithmic noise rate at the factor-four boundary under a density cap

Research note, author checked, not peer reviewed. In the [mixed-boundary planar diffusion model](../mixed-boundary-ddt-factor-four/README.md), the exact spectral measure separates the reflective population on the upper time interval when b<4a. At the touching threshold b=4a, exact separation remains unique for atomless populations but is [not uniformly robust without a concentration cap](../mixed-boundary-ddt-separated-mass-noise/README.md). Here we add a fixed **Lebesgue density cap** on both nonnegative physical populations and obtain the sharp deterministic logarithmic rate for estimating the **total blocking conductance weight**, not the particle number or the full distributions.

Use the same normalized parallel admittance model, with positive a, support [a,b] and b=4a. Assume 0≤dμ_T/dτ,dμ_B/dτ≤M fixed. A full fixed low-frequency interval 0≤ω≤Ω (Ω>0) is observed to uniform absolute error δ; any larger fixed compact frequency band is allowed for the lower. For small δ, the optimal worst-case error in the mass of μ_B is of order
```
1/log(1/δ).
```
The upper can use finitely many prescribed low frequencies growing logarithmically, as in the preceding moment-control note. The lower keeps the transmissive total weight exactly fixed. The constant can depend on the known interval, density cap and frequency band. No claim is made about a real cell's density or noise class.

## 1. Upper bound: test the half-interval using an L¹ polynomial approximation

The effective signed measure ν=μ_T+D_4μ_B−μ_B has uniformly bounded density on [a,4b]. Its mass on [b,4b] is the total blocking weight, with no atom at b. From the preceding note, two feasible models have signed moment discrepancies at most `C δ^α K^j` for all j≥0, with known positive α and K fixed by the band. Therefore for a polynomial `p(τ)=Σ p_j τ^j`, the readout discrepancy is at most `Cδ^α∑|p_j|K^j`.

Map the full time interval affinely to z∈[−1,1], and set z=cos θ. The step indicator of the upper time section becomes an even periodic step in θ (one symmetric arc), with finitely many jumps. Convolve it on the circle with the normalized nonnegative kernel
```
J_m(θ) = C_m [sin(m θ/2)/sin(θ/2)]^4
```
of mass one. It is an even trigonometric polynomial of degree 2(m−1). Its first absolute angular moment is O(1/m): its unnormalized total integral is ≳m³ from |θ|≤c/m, and the integral with |θ| is O(m²) by `|sin(mθ/2)/sin(θ/2)|≤min(m,C/|θ|)`. The step's translation modulus in L¹ is O(|θ|), so its convolution error in L¹ is O(1/m). Since `|d z|≤dθ`, the induced real-time polynomial p_m has the same O(1/m) L¹ approximation rate, up to the fixed affine scale. Integration against the density-capped signed measure costs only O(1/m).

The even convolution has cosine coefficients bounded by 2 (its values stay in [0,1]); `cos(jθ)=T_j(z)` is the Chebyshev polynomial. The weighted coefficient norm ∥p∥_K=∑|p_j|K^j is submultiplicative. The recurrence `T_(j+1)=2z T_j−T_(j−1)` with the fixed affine z= z(τ) gives a bound exponential in j, hence `∥p_m∥_K≤C_1^m` after including the finite sum of angles. The readout error is at most `C[δ^α C_1^m+1/m]`. Taking m a sufficiently small constant times log(1/δ) gives the desired upper. This upper uses an L¹ polynomial approximation paired with a **density** bound, not a uniform approximation to a discontinuous test.

## 2. Matching lower with nonnegative bounded densities

Choose a fixed small symmetric interval [b−ℓ,b+ℓ] about the touching boundary, wholly inside the union of the two effective time intervals, with its right half's quarter-dilate inside [a,b]. In its rescaled coordinate x=(τ−b)/ℓ, define for even n
```
f_n(x)=sin((n+2) arccos x),      −1≤x≤1.
```
These are bounded by one. Every polynomial of degree at most n has zero integral against f_n(x) dx: under x=cos θ, `sin θ sin((n+2)θ)=[cos((n+1)θ)−cos((n+3)θ)]/2`, orthogonal to cosines of order at most n. Meanwhile
```
|∫_0^1 f_n(x) dx| = (1/2)[1/(n+1)+1/(n+3)] ≍ 1/n,
```
as the two sine terms at θ=π/2 have opposite signs. Thus a fixed small multiple η_n of this signed density in τ has zero moments through n but different upper-half mass by order 1/n.

Embed it as a difference of two feasible positive models. Write η_low and η_high for its restrictions below and above b (there is no atom at b). Set the blocking difference to `D_(1/4) η_high`, and the transmissive difference to `η_low+D_(1/4) η_high`. Then their effective ν difference is exactly η_n. Both signed physical differences are bounded densities on [a,b], with fixed caps smaller than any selected M by taking a sufficiently small fixed amplitude. Choose a common positive baseline density in the affected regions to realize them as the difference of two nonnegative admissible spectra. The transmissive total difference is the zero zeroth moment of η_n. The blocking total changes by the upper-half mass computed above.

To bound spectral differences, uniformly approximate `T(iωτ)` on this small real-time interval by the first n terms of its Taylor series about b in τ. A fixed complex disk around b with radius R_τ>ℓ lies in Re τ>0. At every ω≥0 the poles in τ lie on the imaginary axis (ω=0 is constant), and the kernel is uniformly bounded on that disk for ω in the stated compact band. Cauchy estimates thus give a uniform geometric polynomial tail O((ℓ/R_τ)^n). All lower moments cancel against η_n, so the spectrum difference is exponentially small in n on the **whole** band. Select even n a large constant times log(1/δ); midpoint data fit both exact spectra and give a blocking-weight difference ≳1/log(1/δ). This is a sharp threshold for the stated bounded-density class, not a limit specific to an inversion code.

## Replay

Run `python3 check.py | cmp - replay.txt`. The rational tests verify high-mode cancellation in the cosine basis, the explicit half-interval endpoint value, and the geometric density embedding constraints over several scales. The continuum bound uses the written kernel and analytic remainder arguments.
