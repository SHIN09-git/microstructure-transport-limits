# Exact identifiability and sharp finite-window resolution of depth-dependent thermal shear

Research draft, author checked; not independently reviewed or experimentally validated.

**Motivation.** [Wang and Ban (2026), §§II.4–5](https://arxiv.org/html/2609.13536v1) give the single-face surface-source ambiguity and distinguish internal displacement. [Wang et al. (2016), transducerless thermoreflectance](https://patrickehopkins.com/wp-content/uploads/2016/08/wang2016ad.pdf) explicitly distinguish finite-depth optical heat deposition from thermal penetration. We use an ideal, spatially registered and independently calibrated deposition profile to address a different inverse question: what depth-dependent shear is visible without reading an internal plane, and how stable is the information? Inverse Laplace instability itself is classical; the result below makes it sharp within the nonlinear admissible conductivity class.

## Forward measurement

Take the half-space z≥0, periodic in x∈ℝ². Fix reduced constants a,C>0 and SPD S. For a bounded two-vector b(z), physical conductivity has blocks (S+b(z)b(z)ᵀ/a,b(z);b(z)ᵀ,a). With B(z)=∫₀ᶻb(w)/a dw the volume-preserving shear x=ξ+B(z) turns the conductivity into diag(S,a) in the weak equation, leaves the front fixed, and sends a laboratory source H(x,z) to H(ξ+B(z),z). This only uses bounded B' and is valid for e.g. piecewise smooth b as well. Top flux is zero and the Laplace-transformed field decays at infinity.

Illuminate with known planar harmonic k and depth profile A(z) supported in [0,L], with 0<A₋≤A(z)≤A₊ there; fix A smooth on that interval (a jump to zero outside is allowed). Real uniform-background plus cosine illumination and a signed, registered front readout can isolate the complex +k Fourier coefficient, absorbing the factor 1/2 into A. At real Laplace s>0 let γ=sqrt[(sC+kᵀSk)/a]. The half-space Neumann Green kernel at the front is exp(−γz)/(aγ); after multiplying by known aγ the measured coefficient is
```
F_k(γ)=∫₀ᴸ e^(−γz) A(z)e^(i k·B(z)) dz.
```
The parameters a,C,S and the in-plane registration are assumed known. One may obtain a,S separately by a calibrated surface-source experiment if C is known; the present theorem does not address their simultaneous recovery or optical calibration. Fix two noncollinear k, and for each a fixed positive γ interval with nonempty interior in its accessible Laplace range. The intervals need not be identical.

Equal exact data imply equality of the entire functions F_k in γ and then all the ordinary weighted moments; polynomial density on [0,L] gives equal e^(ik·B(z)) almost everywhere, hence everywhere by continuity. Each difference k·(B−B̃) is continuous, integer-in-2π valued and zero at z=0; hence it vanishes. Both modes together determine the full B and b=aB' a.e. The periodic phase does not give a gauge once anchored at z=0. By contrast a front-boundary source independent of any depth deposition keeps the standard exact shear ambiguity.

## Bounded-window minimax law for integrated shear

For class B(0)=0, ||B'||∞≤M with M>0, the worst deterministic L²(0,L) uncertainty in B from noisy normalized F on the two fixed real intervals, each with uniform absolute error ε, has order
```
log log(1/ε) / log(1/ε).
```
Constants depend on L,M,A,k and the observation intervals. The theorem is order-sharp, not an uncertainty guarantee at a specific instrument noise. Measuring noisy physical temperature on a fixed window instead is equivalent up to a constant, since aγ is uniformly bounded above and below there. The upper bound needs only O(log(1/ε)/log log(1/ε)) strategically chosen samples per mode with worst-case bounded errors; the lower bound applies to continuous readout.

### Upper bound

It suffices to bound the diameter of profiles consistent with data (two admissible profiles have readout difference ≤2ε). For each mode set q(z)=A(z)(e^(ik·B(z))−e^(ik·B̃(z))); q has a uniform Lipschitz bound. On one interval [γ₀,γ₁] and for integer n let h=(γ₁−γ₀)/n, c=1−e^(−hL), and y=(1−e^(−hz))/c. The increasing change of coordinates has derivatives and inverse derivatives uniformly bounded including the second derivatives; hence g(y)=e^(−γ₀ z(y)) q(z(y)) z'(y) is uniformly Lipschitz. Its j-th power moment, j≤n, is
```
c^(−j) Σ_(m=0)^j (−1)^m binom(j,m)[F_k(γ₀+mh)−F̃_k(γ₀+mh)].
```
With c comparable to 1/n, all have modulus at most 2ε(C₁n)^n. The shifted orthonormal Legendre polynomial at degree j≤n has monomial coefficient ℓ¹ norm ≤C₂^(j+1): for instance the ordinary shifted recurrence multiplies by (2y−1) with monomial ℓ¹ norm 3 and uniformly bounded coefficients, and L² normalization multiplies by sqrt(2j+1). Thus the projection through degree n has L² norm ≤ε(C₃ n)^n after enlarging the constant. The omitted tail is O(1/n): the shifted Legendre quadratic form is ∫₀¹ y(1−y)|g'|²dy and its eigenvalues are j(j+1). For an elementary justification, the rescaled derivatives p'_j/sqrt(j(j+1)) are orthonormal in L² with that weight by integration by parts. Bessel's inequality applied to g' bounds Σ j(j+1)|<g,p_j>|², and polynomial density gives Parseval. Choose n=floor[c_* log(1/ε)/log log(1/ε)] with c_* small; the finite-dimensional noise term is o(1/n).

Weights and change of variables are bounded above and below, so both phase differences have L² norms O(1/n). Their Lipschitz bounds imply L∞→0 uniformly at this noise level (if a difference has height H, an interval of length comparable to H carries height at least H/2). For small enough errors their phases never reach opposite values. The continuous lift based at 0 consequently has pointwise magnitude of k·(B−B̃) ≤(π/2)|e^(ik·B)−e^(ik·B̃)|. Two noncollinear modes give the stated upper bound. Selecting any feasible profile is sufficient for the minimax existence assertion; numerical inverse conditioning or algorithm cost is not assessed.

### Lower bound with exactly canceled nonlinear phases

Choose a fixed unit vector e perpendicular to the second k and write ν=k_first·e≠0. Choose an interior compact interval I=[ℓ,r]⊂(0,L), and let x map it affinely to [−1,1]. On I put ψ_N(z)=(1−x²)^(3/2)T_N(x), zero outside, with T_N(cos θ)=cos(Nθ). The first N−4 polynomial moments vanish: under x=cos θ a polynomial of degree j times ψ_N dx becomes cos(Nθ) times a polynomial in cos θ of degree ≤j+4, orthogonal for j+4<N. Also ||ψ_N'||∞≤C(N+1); the derivative of T_N has the 1/sin θ factor canceled by the weight. Its L² norm is bounded below independently of large N, since the integral is a positive fixed weight times cos²(Nθ). For a sufficiently small fixed d>0 put
```
B_±(z)= ±e ν^(−1) arcsin[d ψ_N(z) / (N A(z))].
```
These belong to the same Lipschitz class and have difference of order 1/N in L². The other mode is identical. For the first mode the **exact** weighted phase difference is 2i d ψ_N/N; no product of low-order linearized terms remains. Taylor expansion of e^(−γz) on the fixed compact window yields sup data difference ≤(C₄/N)(C₅)^(N−4)/(N−4)!, by the vanishing moments. Choose N of order log(1/ε)/log log(1/ε) large enough that the data separation is ≤2ε; an identical noisy record is then consistent with both. In the same construction the L² difference of b(z) itself does not vanish: on I, the derivative leading oscillatory term is proportional to sin²θ sin(Nθ)/A(z) plus O(1/N) in L². Its squared weighted oscillation tends to a positive limit. Thus bounded b with no additional regularity modulus does not admit uniform stable recovery of pointwise conductivity, even though exact noiseless identifiability holds.

## Checks and what this does not establish

Run `python3 check.py | cmp - replay.txt` for exact orthogonality and finite-difference sign checks and a finite numerical diagnostic. The mathematical assertions use the continuum proof, not the diagnostic. Heating must be a known volumetric source and the whole signed Fourier coefficient must be read; a conventional phase-only or surface-absorbing setup does not automatically satisfy these hypotheses. The lower and upper law are for a fixed *bounded real Laplace window*, not an arbitrary complex-frequency band, unbounded observation range, interior detector, or joint optical and thermal inversion. No proposed geometry is claimed as a real sample or manufacturing tolerance, and no journal rank is inferred from precursor papers.
