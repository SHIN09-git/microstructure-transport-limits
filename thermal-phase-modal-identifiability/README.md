# Two phase-only modal thermal spectra identify an isotropic stratified half-space

Author-checked research note, not independently reviewed, not experimental validation. [Frequency-domain thermoreflectance inverse work](https://doi.org/10.1021/acsami.3c13658) fits phase to infer thermal properties and in particular distinguishes Fourier/modal predictions from an aggregate probe-beam temperature. The ideal acquisition studied here instead resolves a **single lateral Fourier mode** at a time; two modal spectra are not two ordinary pump-beam spot sizes. In this idealization, we prove exact identifiability, its sharp two-mode count, and exact finite-sampling failure. The conclusions do not promise stable inversion of finite/noisy data, or reanalyze the paper's GaN–diamond samples.

## Model and results

Let isotropic thermal conductivity κ(z) and volumetric heat capacity C(z) be positive, bounded above and below, C² with bounded derivatives, and constant sufficiently far into z≥0. Assume the far effusivity √(κ∞ C∞) is known (its absolute value only is needed to set the scale). For lateral wave number k≥0 and Laplace frequency s, solve

    −(κ T_z)_z+(k²κ+s C)T=0,

with boundary flux one into the half-space and decaying solution at infinity. Write Z_k(s)=T(0). Allow an unknown, real, nonnegative, frequency-independent contact resistance R in series at the surface, so the measured impedance is H_k(s)=R+Z_k(s). The contact law has no heat capacity or additional unknown depth and no lateral coupling. Consider true phase arg H_k(iω) on an arbitrary nonempty open subinterval of positive frequencies; intervals at different k need not coincide.

1. True phase on one open interval determines H_k up to a positive factor. This remains a uniqueness statement if each mode's measured phase includes its own unknown constant offset and linear-in-frequency delay (phase may be reported modulo 2π).
2. Any two distinct lateral wave numbers, including two nonzero ones, uniquely determine κ,C and R in physical depth with the far effusivity prior. Without the prior they are determined up to one common absolute scale. One mode, even full exact complex H_k, cannot identify both profiles, even at a fixed homogeneous reference in the observable.
3. Any finite set of complex samples at arbitrary distinct (k,ω) can be held exactly fixed while hiding a small conductivity change in a prescribed depth interval and adjusting heat capacity in a second, disjoint interval. The substrate and R can be held fixed. Thus arbitrarily many finite *phase* samples are also insufficient in this nonparametric class.

## Phase to absolute impedance ratio

The trace at z=0 is a bounded functional on the form domain with energy ∫κ|T_z|²+k²κ|T|²+C|T|². The spectral theorem for the positive self-adjoint Neumann operator in L²(C dz) gives

    Z_k(s)=∫_[0,∞) dµ_k(t)/(s+t),        ∫ (1+t)^−1 dµ_k(t)<∞

with µ_k nonnegative. For example, rigorously take g=(1+A)^(-1/2) acting on the trace functional by the form-space duality; the spectral measure of g supplies dµ=(1+t)dν_g. The resolvent applied in the form space is the weak solution of the unit-flux boundary problem. This representation follows from positivity, not from an assumed discrete RC fit. Except for the cut on the negative real axis, the impedance is analytic and nonzero: its imaginary part has strict sign off the real axis, and the value is positive on s>0. The same statements hold after adding R.

For positive real s the variational inverse impedance is comparable, with fixed positive coefficient bounds, to √(k²+s) by direct comparison against the constant-coefficient half-space. On Re s≥0 each Stieltjes term has argument in an interval of width ≤π/2, so projecting the terms to the direction central to that interval gives

    c[ R+(k²+|s|)^(-1/2) ] ≤ |H_k(s)| ≤ C[ R+(k²+|s|)^(-1/2) ],

with possibly different constants for two candidate samples. If phases agree on the interval, take the quotient F=H_k,1/H_k,2. It is real positive on that imaginary-axis segment. Since F obeys conjugation symmetry, F(s)=F(−s) there. The identity theorem extends this equality throughout the open upper half-plane (where both expressions are analytic), and by conjugation throughout the lower. This glues away the negative cut by even reflection. The quotient is bounded near zero (for k=0 both substrate impedances grow as |s|^-1/2; for k>0 both are comparable to positive constants) and grows at most O(1+|s|^1/2) in the whole plane, even when one contact R vanishes. The singularity at zero is removable; Cauchy's estimates imply the entire quotient is a constant, positive. This argument is an exact analytic uniqueness statement, not a phase-to-magnitude stability bound.

When offsets and delays are admitted, equality modulo 2π on the interval says the difference of continuous real-analytic true phases is an affine function there, hence on all positive ω. True phases lie in (−π/2,0), so the linear term vanishes as ω increases. The difference vanishes as ω goes to zero: for k>0 the response tends to positive real by coercivity, and for k=0 the known homogeneous far segment has admittance √(κ∞C∞)√s; transfer over any fixed finite surface layer changes it by O(|s|), so its impedance with any finite R has phase limit −π/4 at iω. Thus the offset ambiguity does not alter the true-phase equality after analytic continuation. This is not a practical phase-unwrapping or instrument delay calibration prescription.

## Two modes and the remaining scale

As s→+∞, Z_k(s)→0. H identification up to a constant gives series resistance and bulk Z up to the same factor. Transform into thermal travel-time coordinate x and define g,p by

    x(z)=∫₀^z √(C/κ) dζ,      g(x)=(κ C)^(1/4),      p(x)=κ/C.
    ψ=g T,      −ψ''+(g''/g+k²p)ψ=−sψ.
    Y_k(s)=1/Z_k(s)=g(0)²[m_k(s)+g'(0)/g(0)],     m_k=−ψ'(0)/ψ(0).

Primes now mean x derivatives. To check normalization, κ T_z=g² T_x; expanding ψ=g T cancels the first derivative. For bounded Schrödinger potential Q_k=g''/g+k²p, the Dirichlet admittance m_k(s) lies between √(s−∥Q_k∥∞) and √(s+∥Q_k∥∞) at large positive s by variational comparison. Consequently the √s coefficient and constant term in Y determine g(0)² up to absolute impedance scaling, but determine g'(0)/g(0) exactly without the scale. Dividing and subtracting these terms determines the normalized m_k. The classical [Borg–Marchenko half-line uniqueness theorem, as formulated by Simon](https://annals.math.princeton.edu/1999/150-03/p07), gives Q_k(x) from its normalized m function. No new inverse spectral theorem or raw-noise stability is claimed.

For distinct k₁,k₂, both recovered Schrödinger potentials are in the *same* x variable of the material, because the travel-time transform is independent of k. Thus identify p=(Q_(k₂)−Q_(k₁))/(k₂²−k₁²) and Q_0=Q_(k₁)−k₁²p. Solve g''=Q_0 g with g'(0)/g(0) known; the positive physical solution is determined up to one scalar, fixed by g(∞)^2=√(κ∞ C∞). Recover

    z(x)=∫₀^x √p,     κ=g²√p,    C=g²/√p.

The resulting bulk scale fixes R from the same quotient; with unknown far effusivity the transformation (κ,C,R)↦(aκ,a C,R/a) keeps the phases and is the only claimed scale ambiguity. If κ normal and tangential are independent there is a depth-change gauge, and no physical-depth uniqueness is claimed in that wider model.

One mode k>0 cannot suffice: start with constant positive g_0,p_0, perturb g smoothly and compactly away from x=0, and choose p=p_0−g''/(k²g) positive by taking the perturbation small. Potential Q_k, surface g,g', and far uniform material are all unchanged, so the full response is unchanged. The inverse physical depth map still exists and gives a smooth positive material, and the conductivity/heat-capacity product differs where g changes. For k=0 instead leave g fixed and change p arbitrarily by a small compact perturbation; neither Q_0 nor the surface factors depend on p. These are exact bulk counterexamples, not unspecified ill-conditioning.

## Finite-sample nonlinear compensation

At a homogeneous background let γ_j=√(k_j²+iω_j C/κ) with Re γ_j>0, and normalize the temperature Dirichlet value to one. The derivative of Y_j for fixed boundary value is the symmetric bilinear form derivative

    δY_j = ∫ exp(−2γ_j z)[ (γ_j²+k_j²)δκ + iω_j δC ] dz .

This uses no conjugate of the test solution, as the scalar differential equation is complex symmetric; the state derivative cancels by stationarity in the bilinear form. At each finite nonzero ω the boundary problem is uniformly coercive after a fixed rotation in the complex plane, so the measurement maps are smoothly differentiable in finite real parameters. Finite samples Y_j and H_j are equivalent for fixed R and nonzero Y_j.

Keep only the δC derivative and require it be supported in the compensating interval. Its real and imaginary functionals for all j are jointly independent: a real relation gives a complex linear combination of exp(−2γ_j z) and their conjugates vanishing on the interval; the γ_j all lie strictly in the first quadrant and are distinct for distinct (k_j,ω_j), so ordinary exponential independence forces every coefficient to vanish. Therefore finitely many real smooth compactly supported heat-capacity controls can give a square invertible Jacobian into all real and imaginary readings. Perturb conductivity in disjoint target support, and use the finite-dimensional implicit function theorem to cancel exactly with those controls. Smallness maintains positivity/smoothness, contact fixed, and the same far material. No numerical stability, finite-parametric sample count, or multi-instrument transfer calibration is inferred.

The finite arithmetic replay checks the thermal-coordinate reconstruction algebra for a chosen rational model and the distinct finite-sample exponents through their squares; it is not an instrument or an inverse solver.

    sha256sum -c SHA256SUMS
    python3 check.py | cmp - replay.txt
