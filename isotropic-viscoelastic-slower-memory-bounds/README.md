# Sharp isotropic bounds for emergent memory at a common local rate

Author-checked research note; not peer reviewed. This compares the anisotropic [lamination optimizer](../optimal-viscoelastic-slower-memory-lamination/README.md) with isotropic scalar composites. The two phase elastic limits are 1, local relaxation amplitudes 0<a<b, and common intrinsic rate r. Let f∈(0,1) be the volume of phase a and d≥2 the scalar spatial dimension. Assume the effective tensor is isotropic for all positive contrasts, as with an isotropic or symmetry-enforced microstructure. In d=2 this includes quasistatic antiplane viscoelasticity.

Use Δ=b−a, m₁=f(1−f)/d, τ₋=(1−f)/d, τ₊=1−f/d. Define the per-contrast-mass reward for slower relaxation

    G(t)=Δ² t / [(b−Δt)(b+1−Δt)].

Then **the sharp minimum total slower mass is f G(τ₋)**, attained by a coated inclusion assemblage with phase a cores. Moreover if the explicit sufficient condition below holds, **the sharp maximum is (m₁/τ₊) G(τ₊)**, attained by interchanging core and shell phases. Unlike subtracting independently chosen Hashin–Shtrikman bounds at two contrasts, this uses a single spectrum for the same microstructure.

### Moment identity and minimum

In the [directional contrast representation](../viscoelastic-fixed-volume-directional-spectral-budget/README.md), ν has mass f and trace of its first-moment tensor f(1−f). Indeed for a unit direction e its moment is ||Pχe||². Summing over orthonormal directions in a periodic cell via Fourier projection onto gradients gives Σ_{k≠0}|χ̂(k)|²=f(1−f). Isotropy of the response in contrast makes the first-moment tensor scalar, so its directional moment is m₁. The total slower mass is ∫G(t)dν by the earlier static-gap formula and inner laminate representation. Since G is strictly convex on [0,1), Jensen gives f G(m₁/f)=f G(τ₋). The classical [coated inclusion formula](https://www.cambridge.org/core/books/abs/theory-of-composites/assemblages-of-spheres-ellipsoids-and-other-neutral-inclusions/261E4826C2EF0D771BB379AE8BC49D46) gives ν=f δ_(τ₋) for the core of phase a, so exact attainment holds in that assemblage model.

### Sufficient sharp maximum region

Put A=Δ²,B=Δ(2a+1),D=a(a+1), y*=d/f. The sufficient inequality is

    D[(A+B)(y*)²+2 A y*] ≥ A².

Consider the probability distribution t dν/m₁, which ignores any zero atom, and y=1/(1−t). It has E[y]≤y* from the universal ∫(1−t)^{-1}dν≤1. The reward is Δ² m₁ times the expectation of

    R(y)=y²/(A+B y+D y²),      y≥1.

It is increasing and its second derivative has sign A²−3AD y²−BD y³. Thus it is either concave throughout this half-line or first convex and then concave with one inflection. The tangent at y* lies above R globally if its value at 1 is at least R(1): that check also ensures y* is in the concave region, since a tangent to a strictly convex segment would lie below R(1). On the earlier convex segment the maximum of R minus the tangent occurs at an endpoint; the concave side is below the tangent. Direct rational subtraction gives the sign of the tangent-at-1 condition as exactly the displayed inequality (a positive factor times (y*−1)² is omitted). Hence E[R(y)]≤R(y*) by taking the expectation of the affine majorant and using E[y]≤y*. This yields the stated upper bound.

With phase b cores and phase a coating, the coated inclusion formula instead gives a measure with an atom m₁/τ₊ at τ₊ and the remainder at zero. Its first moment and ∫t/(1−t)dν=1−f both saturate the needed values, so it attains the estimate. The sufficient condition includes every all-concave region A²≤3AD+BD but can hold even when R initially bends the other way. If the condition fails this proof does not determine the maximum.

### Exact example

For d=2, f=1/2, a=1,b=3, the sharp isotropic interval is [2/35, 2/15] for the total slower mass. This does not promise that every interior value has a prescribed finite geometry; the two displayed extrema are attained by the ideal coated-disk assemblages. The analysis concerns model relaxation mass, not wave damping, magnitude at one frequency or lab-tested composites.

Replay: python3 check.py | cmp - replay.txt.
