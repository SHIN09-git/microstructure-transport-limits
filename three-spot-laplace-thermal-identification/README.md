# Three Gaussian spot sizes identify a pointwise Laplace thermal scale

Author-checked research note; not peer reviewed. This is a positive identification result in an ideal normalized halfspace experiment. It does not invert the analytic continuation from finite sinusoidal data.

At one **positive real Laplace frequency** s>0, let the scalar conductivity multiplier κ(s)>0 and heat capacity C>0 be unknown. Normalize the radial power in squared wavenumber to b exp(−bq) dq, and assume the same unknown real contact offset R and positive gain G across all normalized spots. The collocated readings at spot parameters b are then

    Y_b = R + (√π G/κ(s)) H_b(t),
    H_b(t) = √b exp(b t²) erfc(√b t),
    t = sqrt(Cs/κ(s)).

Any three distinct spot sizes uniquely determine t, the common offset R, and G/κ(s). Thus they determine C/κ(s), not C and κ(s) separately unless a scale is calibrated. The normalized shared-offset premise matters; a spot-dependent contact must be modeled separately.

### Monotonic ratio

Order 0<b₁<b₂<b₃ and form the observable ratio (Y₃−Y₂)/(Y₂−Y₁). It equals J(t)=(H₃−H₂)/(H₂−H₁). In the exact integral representation

    H_b(t) = (2/√π) ∫₀∞ exp(−u²/b−2tu) du,

write g₁₂=exp(−u²/b₂)−exp(−u²/b₁)>0 and g₂₃=exp(−u²/b₃)−exp(−u²/b₂)>0. The ratio g₂₃/g₁₂ is strictly increasing in u: with v=u², p=1/b₂−1/b₃>0 and d=1/b₁−1/b₂>0, it is (exp(pv)−1)/(1−exp(−d v)). Its logarithmic derivative in v is p/(1−exp(−p v))−d/(exp(d v)−1)>0 since the two terms straddle 1/v. Hence J(t) is the expectation of a strictly increasing function of u under g₁₂(u) exp(−2tu) normalized as a probability. Exponential tilting strictly decreases this expectation: its derivative is minus twice the covariance with u, strictly positive before the minus sign by a two-independent-copy covariance identity. Therefore J uniquely identifies t. The two remaining affine unknowns follow by linear equations.

The limiting observable interval has endpoints

    J(0) = (√b₃−√b₂)/(√b₂−√b₁),
    J(∞) = (1/b₂−1/b₃)/(1/b₁−1/b₂).

The first is immediate. The second follows because exp(−u²/b_j)−exp(−u²/b_i) is (1/b_i−1/b_j)u²+O(u⁴) as u→0, and the Laplace integral concentrates there as t→∞. This concentration makes high-t inversion poorly conditioned: J(t)=J(∞)+O(t^{-2}) by the same expansion. At an interior physical point with positive unconstrained gain and strictly positive common contact, two readings alone allow local continuum ambiguity: for every sufficiently nearby t, solve the two affine equations and preserve positivity by continuity. Three is minimal for that formulation, not for a known offset or independent physical constraints.

The forward formula is for identical Gaussian pump/probe profiles with explicitly normalized integrated power. [Prior halfspace Gaussian results](../gaussian-thermal-atomic-diffuse-memory/README.md) address relaxation signs, not this identification. Neither instrument noise nor finite inverse-Laplace recovery is bounded here.

Replay: python3 check.py | cmp - replay.txt. The bundled exact test verifies limits for b=(1,4,9), which give (5/27,1); the analytic proof gives monotonicity for arbitrary three sizes.
