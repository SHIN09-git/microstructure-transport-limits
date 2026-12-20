# Static rational moments give positive reduction with logarithmic rate-span cost

Author-checked research note; not peer reviewed. This removes the need for pre-known local bin moments in the [previous passive reduction](../viscoelastic-static-moment-passive-reduction/README.md). It also sharpens the worst-case mode choice alongside the [quantile and wide-span lower bounds](../viscoelastic-passive-compression-wide-span-lower/README.md).

Let Ω be a finite nonnegative relaxation rate measure supported in [a,b] with 0<a≤b and mass W. There exists a positive model with the same mass and at most

    O((1+log(b/a))(1+log(1/η)))

atoms with error ≤C η W uniformly over all real times t≥0 and over all Laplace frequencies Re s≥0. More precisely the Laplace error is uniform in the fixed larger sector |arg s|≤3π/4. The approximation uses one **global** positive quadrature matching rational moments whose shifts are positive real; no subdivision of Ω or direct dynamic experiment is required. In the common-rate homogenization model those moments are accessible by static compatible solves at positive coefficient combinations.

### Rational probe kernels

For each dyadic scale σ covering [a,b], including a,b, define z_σ(r)=(r−σ)/(r+σ). The elementary Laplace kernel is

    s/(s+r) = s(1−z) / [s(1−z)+σ(1+z)].

For a given complex s in the sector, choose σ with |s|/σ∈[1/2,2], except that σ=a handles |s|≤a/2, and σ=b handles |s|≥2b. In the middle range the denominator divided by σ has a uniform nonzero lower bound for z∈[−1,1]: it is a positive-coefficient combination of 1 and s/σ, and the compact angle sector omits the negative real ray. It stays nonzero in a fixed complex neighborhood of that real interval, uniformly over the compact family. At the low extreme z≥0 and the denominator divided by σ has lower bound (1+z)−(1−z)/2≥1/2. At the high extreme z≤0 and dividing by s gives the corresponding (1−z)−(1+z)/2≥1/2. In each range the normalized numerator is uniformly bounded in a fixed neighborhood of its z interval. Chebyshev approximation therefore yields polynomials of degree m in the selected z_σ with uniform error C ρ^{-m}, for a fixed ρ>1 independent of b/a or s.

Take one positive atomic measure integrating all [z_σ(r)]^j, j=0,…,m, at all scales exactly. This is finite-dimensional positive quadrature: the normalized moment vector lies in the convex hull of the continuous curve of test function vectors for r∈[a,b]; Carathéodory gives at most 1+mL atoms for L scales, counting the shared constant once. Both measures have mass W, so for every s the polynomial for its selected scale gives error ≤2Cρ^{-m}W. Take m of order log(1/η). The result is an exact-existence construction and does not assert good conditioning of a particular numerical moment solver.

### Time error and static access

The Laplace transform of the time-domain difference is the Laplace–Carson difference divided by s. For t>0 deform the inverse contour to rays of angles ±3π/4 at radii ≥1/t connected by the circular arc of radius 1/t through the right half-plane. The original rates lie on the negative axis, outside the deformation. The arc contributes O(η W), and the rays are bounded by CηW∫_{1/t}∞ exp(−ut/√2) du/u=O(η W). For justification at infinity, the two masses match and their rates have compact support, so the difference divided by s is O(|s|^{-2}). At t=0 the two time curves agree exactly. This gives the uniform-time bound.

For the common-rate slower measure Ω, use the compression λ with r=r₀/(1+λ) and dΩ=dμ_g/[λ(1+λ)]. The z_σ powers are linear combinations of inverse powers of r+σ, whose moments reduce to

    σ^{-l} ∫ (1+λ)^{l−1}/[λ(λ+1+r₀/σ)^l] dμ_g.

Partial fractions have a possible term in 1/λ (known from the three static homogenizations), and only inverse powers of T+βI for β=1+r₀/σ>0. These use repeated positive static solves equivalent to projection with C+M/β. The mass W is already known from the static gap and the intrinsic atom is retained separately. Thus the model can be built without isolation of unknown relaxation bands or evaluation at complex constitutive frequencies. Positivity is a property of the common quadrature weights, not of arbitrary individually fitted frequency models.

Replay: python3 check.py | cmp - replay.txt. The checker verifies the fractional kernel transform and an exact resolvent-moment partial fraction.
