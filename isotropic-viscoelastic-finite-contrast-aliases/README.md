# Finite contrast data admit bounded-complexity isotropic aliases

Author-checked research note; not peer reviewed. The [two-shell memory optimizer](../isotropic-viscoelastic-two-shell-global-optimum/README.md) used the log phase of a reciprocal two-dimensional conductivity response. Here the same representation gives a finite-data interpolation theorem, explicit oriented complexity bounds, and an exact example of nonunique prediction. The class is scalar/antiplane quasistatic, isotropic in two dimensions for every constituent contrast, with fixed phase fraction f and no finite minimum feature constraint.

Normalize one phase to 1 and write h(z) for the isotropic modulus in contrast z. By the argument of the preceding note,

    log h(z)=−2α ∫₀¹ θ(v)/(1−α² v²) dv,
       α=(1−z)/(1+z),     0≤θ≤1, ∫θ=f.

For z>1 use reciprocity h(z)=1/h(1/z); z=1 is fixed. Thus after reciprocal deduplication, N distinct exact positive contrast data are N linear moments of θ, with N kernels w_j(v)=1/(1−α_j²v²).

### Finite-data prediction and realizability

For any consistent N contrast readings, every sharp extreme of one additional positive contrast can be attained by an isotropic rational response whose binary θ changes value at most N+1 times inside (0,1). More generally any admissible N-vector itself admits an exact rational realization with at most N+1 switches. The statements are about ideal multiscale/assemblage closure realizations rather than minimum feature constraints.

Proof: include the extra independent kernel w_*, and take the compact convex set of all N+2 moments (constant-volume moment and N+1 contrast moments) of measurable 0≤θ≤1. It is full-dimensional because the constant and distinct rational kernels are linearly independent, and variations around θ=1/2 map onto the full moment space. A point extremizing the last moment at prescribed first moments is a boundary point, with a nonzero supporting normal. Thus some nonzero linear combination K of these kernels and the constant is maximized by its representing θ, without any equality constraints. The optimum has θ=1 on K>0, zero on K<0; the zero set is finite since multiplying by the product of the N+1 denominators yields a nonzero polynomial in v² of degree at most N+1. Therefore θ has the stated switch bound. The same construction reproduces any original N-vector by introducing an auxiliary extra contrast, regardless of whether its original θ was binary.

A binary interval phase gives rational h by integrating each interval as a product of factors linear-fractional in α. It is positive complete Bernstein and has the reciprocal identity. The classical result of [Milton and Putinar, §2](https://doi.org/10.1016/j.exmath.2022.12.005) gives multicoated-disk realization. One can also construct it directly using the classical rank-two laminate representation (see their eqs. 2.10–2.11): the rational h determines a finite directional measure satisfying the [two static budgets](../viscoelastic-fixed-volume-directional-spectral-budget/README.md). The normal inner/orthogonal outer laminate realizes h along one axis. Its other axis gives 1/h(1/z) by the scalar series/parallel reciprocity of the two laminations. Hence the same construction is isotropic in this reciprocal case. Volume is still f from h′(1). These facts use prior composite realizability, not a new realizability theorem for arbitrary tensor microstructures.

### Exact alias

With f=1/2 consider first θ=1 on [1/4,3/4]. A different θ supported at both endpoints, with the coated-disk parameter q=15/46 from the preceding note, has the same h(1/2)=39/55. At z=1/3 they give 45/77 and 215/369, respectively. Both are exact isotropic rational realizations. More generally if data come from θ bounded strictly between zero and one, a small continuous perturbation orthogonal to the N kernels and the constant but not the extra kernel yields identical data and distinct extra prediction. This perturbation can be taken proportional to the orthogonal projection of the extra kernel onto the complement of the measured span. The bounded switch construction realizes the endpoints; finite positive-contrast accuracy does not rule out structural ambiguity.

Replay: python3 check.py | cmp - replay.txt.
