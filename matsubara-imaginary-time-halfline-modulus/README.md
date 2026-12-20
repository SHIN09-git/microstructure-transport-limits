# Half-line spectral support: sharp imaginary-time resolution

Author-side checked theorem and simple exact ceiling checks; no independent review, experiment, or priority claim. For the scalar positive normalized fermionic law supported on a known half-line [A,∞), with an absolute p-th moment bound (p>1) and slack to include a small exponentially decaying family on that half-line, the W1 modulus from the entire [0,β] curve is Θ(1/√log(1/ε)). Compare the [two-sided imaginary-time result](../matsubara-imaginary-time-unbounded-modulus/README.md). A fixed graded mesh also suffices with O(log²(1/ε)) time samples; this count is not claimed optimal. No comparison assumes realistic time and transformed covariance are independent.

## Upper by the exact fermionic transform, without an aliasing assumption

For C(t)=∫e^(−tx)/(1+e^(−βx)) dμ(x), at ω_n=(2n+1)π/β,
∫_0^β e^(iω_n t) C(t)dt = ∫ 1/(x−iω_n) dμ(x).
This follows by first integrating the single kernel, using e^(iω_n β)=−1; absolute integrability justifies Fubini. Hence uniform time error ε contributes at most β ε to each frequency, regardless of correlations. The [half-line positive Matsubara upper bound](https://github.com/SHIN09-git/microstructure-transport-limits/blob/290f19463c7999cdc1595c6f52a4e41b659aef70/matsubara-halfline-spectrum-multiscale/README.md) proves the asserted upper, even with only a selected set of O(log(1/ε)) frequencies once the exact time integrals are available. 

## Finite graded time mesh without resolving every oscillation separately

For x≥A, C extends holomorphically to Re z>0 and is uniformly bounded by exp(max(0,−A)Re z), also on the real interval including zero. Partition [h,β] into dyadic panels [s,2s], with h=β 2^(−J)≤ε and J=O(log(1/ε)). On each panel the rescaled function is holomorphic and bounded by a common constant on a fixed Bernstein ellipse with interior real part still ≥s/2. Polynomial interpolation at Chebyshev points with degree m=O(log(1/ε)) then has deterministic noiseless error O(ε): the Laurent series on the ellipse gives best polynomial error O(r^(−m)) for a fixed r>1, and the Chebyshev Lebesgue bound O(log(m+2)) absorbs the interpolation overhead by a small increase in m. An ε perturbation of all nodal values increases the panel interpolation error by O(ε log(m+2)). Compute each transform integral of the piecewise polynomial against e^(iωt) exactly in this mathematical model (or to an explicit extra O(ε) error); no frequency-dependent node count is needed because the exponential has magnitude 1 on the real integration path. Discard [0,h] at cost O(ε). This yields O(ε log log(1/ε)) absolute error simultaneously at *every* Matsubara frequency, from O(log²(1/ε)) nodal values. The extra logarithm inside the noise changes no W1 exponent in the half-line theorem. This is a node count, not a bit-complexity or quadrature stability claim at arbitrarily large frequencies.

## Lower: uniformly small for every real time

Introduce y=x−A≥0. For parameter N≥1, form a tentative signed measure on the half-line with density in y
N^(1/4) (1+e^(−β(A+y))) e^(−y) J_0(2√(Ny)).
For Re s>0, the elementary identity ∫_0^∞ e^(−s y) J_0(2√(Ny)) dy = e^(−N/s)/s follows by integrating the Bessel power series. For each fixed N and positive real s the sum of integrals of absolute terms is s^−1 e^(N/s), justifying the interchange. The physical time trace of this signed measure is therefore
N^(1/4)e^(−At) e^(−N/(1+t))/(1+t),
uniformly bounded by C N^(1/4)e^(−N/(1+β)) on the entire time range. Since the time 0 and β kernels sum to one, the total mass m_N of the signed measure is also bounded by twice that same quantity. Correct it by subtracting m_N δ_A, so that the corrected signed family ζ_N has mass zero and still exponentially small time data.

The Bessel asymptotics and continuous bounded small-argument behavior give |J_0(z)|≤C min(1,z^−1/2) for z>0, so N^(1/4)|J_0(2√(Ny))|≤C y^−1/4 uniformly in N. The [NIST asymptotic](https://dlmf.nist.gov/10.17.E3) supplies the large-z bound and the cosine phase below. Thus a common finite positive envelope for |ζ_N| is C e^(−y)y^−1/4 dy plus a fixed atom at A, with all positive moments finite. Add a fixed small multiple of this envelope to an atom (or any compatible base with slack), and use a constant small amplitude ±λ ζ_N, independent of N, to obtain two normalized positive laws in the moment class. The assertion needs nontrivial moment slack; it does not cover threshold priors forcing a unique probability.

For a smooth nonnegative cutoff ψ supported in a closed subinterval of y>0, the test c ψ(y)cos(2√(Ny)−π/4)/√N is uniformly 1-Lipschitz for sufficiently small fixed c. The cutoff excludes the correction atom. On its support,
N^(1/4) J_0(2√(Ny)) = π^−1/2 y^−1/4 cos(2√(Ny)−π/4) + O(N^−1/2),
uniformly. Pairing the test with ζ_N gives ≥c'/√N for large N: the weighted cos² has positive limiting average after y=u² and Riemann–Lebesgue. Take N a sufficiently large constant times log(1/ε) and feed the common midpoint of the two curves. This lower also holds for any adaptive set of exact evaluation sites with independent-of-model, bounded-adversarial additive errors under the same uniform tolerance; it does not assume random errors.

The check uses A=0, β=1 and N perfect fourth powers, showing conservative exact rational ceilings for the tentative and mass-corrected traces using e>2. It checks neither physical spectra nor numerical inversions. Run `python3 check.py | cmp - replay.txt`.
