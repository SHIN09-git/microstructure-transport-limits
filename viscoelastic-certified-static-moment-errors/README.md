# Certified static moment errors for passive viscoelastic compression

Author-checked research note; not peer reviewed. The [rational static reduction](../viscoelastic-static-rational-moment-compression/README.md) and its [joint-load version](../viscoelastic-joint-load-passive-mode-complexity/README.md) assume exact moments. This note supplies a norm-based certification path, preserving positive residues when the input moments come from imperfect static solves. It does not claim that an arbitrary set of displayed raw moments is well conditioned.

### Match Chebyshev, not raw power, error bars

At every rate scale σ use the Chebyshev moments T_j(z_σ(r)) through degree m, where z_σ=(r−σ)/(r+σ). For the two extreme scale regions also use the affine Chebyshev variables on z_σ∈[0,1] and [−1,0], respectively, so the approximation uses the interval in which that kernel is actually analytic. All these are still polynomials of degree j in the same shifted rational functions, so the positive block compression reproduces them.

Normalize by the exact total slower mass W (as an operator on its range). Suppose the computed Chebyshev moments are within δ of the true ones in that normalized operator norm, and find any positive rate measure with exact mass W satisfying the same error boxes. The true measure gives feasibility in the ideal problem. After also applying the exact compression to the feasible measure, the normalized error of its response from the true one is

    ≤ C (δ + ρ^{-m})

uniformly in time and Re s≥0, where C,ρ>1 in the geometric factor are independent of the rate span. Indeed, on each selected scale interval the kernel's Chebyshev series has absolutely summable coefficients with a uniform sum and uniformly geometric tail, by the same fixed complex neighborhood in the rational reduction proof. Polynomial moments of the two admissible models differ by at most 2δ in each coefficient, and both positive measures have the same mass, so the error is bounded by the coefficient sum times 2δ plus twice the tail. The sector contour proof transfers the same estimate to time. This convex feasibility formulation distinguishes measured moment errors from numerical failure to find a feasible positive model. It requires certified W; uncertainty in W needs an additional scale bound.

### Static computation with certified additive residuals

With the common intrinsic rate r₀ and the compressed static operator T, define

    Z_σ(T) = [r₀−σ(1+T)]/[r₀+σ(1+T)].

This is a self-adjoint contraction. Each application uses a positive shifted solve in the relaxed compatible space, rather than an unstable expansion of a large-degree polynomial into shifted powers. If T is coercive, the Chebyshev slower moments can be evaluated as the forms
     
    < [T^{-1}−(I+T)^{-1}] g_E, T_j(Z_σ(T)) g_F >,

with the analogous affine variable for the two extreme intervals. This is just the slow weight (T(I+T))^{-1}. The standard recurrence with additive vector residuals has polynomial error growth. If exact initial vectors are used, the accumulated error at step n is a sum of U_{n−1−j}(Z_σ) times local residuals, where U denotes second-kind Chebyshev polynomials. Since ||U_k(Z_σ)||≤k+1 on a self-adjoint contraction, an upper bound δ_step on each certified residual gives O(n² δ_step), not exponential growth under this error model. Initial and inner-product errors must also be accounted for with the weighted vector norms. This argument does not guarantee ordinary floating-point errors satisfy those residual bounds.

### Semidefinite amplitude: certify regularization by its lost mass

If T has spectrum down to 0, the inverse vector T^{-1}g need not exist in the field Hilbert space. Use w_ε=(T+ε I)^{-1}(I+T)^{-1}g instead, 0<ε<1. Its slower measure is ν multiplied by λ/(λ+ε), so it is positive and below the intended slower measure. The amount deleted is exactly the difference in their total masses. The regularized mass is computable from two shifted static resolvent moments using

    1/[(λ+ε)(1+λ)] =
       [1/(λ+ε)−1/(1+λ)]/(1−ε),

while W comes independently from the gap from the three static effective values. Thus the regularization bias of any bounded Chebyshev test, and uniformly of time/Laplace responses, is at most the certified lost mass (times the appropriate fixed kernel bound in the sector). The decreasing lost mass tends to zero by dominated convergence of the original ν, without assuming uniformly positive M. No universal rate in ε is claimed if the geometry concentrates mass near λ=0.

Replay: python3 check.py | cmp - replay.txt.
