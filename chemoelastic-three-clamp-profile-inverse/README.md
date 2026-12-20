# Three elastic settings identify a radial swelling profile in a calibrated model

Author self-check; not independently reviewed or experimentally verified. This is an exact-data inverse result, without a stability guarantee or a claim to identify arbitrary active electrode materials. It combines the [active radial Hessian](../chemoelastic-active-layer-spectrum/README.md) and [terminal rank-one identity](../chemoelastic-active-layer-terminal-signature/README.md).

## Assumptions and calibration

Fixed known homogeneous bulk K and shear G, radius R and constant positive radial mobility m. An unknown real, bounded radial eigenstrain coefficient β(r) is accompanied by a stress-free chemical slope χ(r)=L−C₀β(r)² that is positive, where C₀=12KG/(K+4G/3) and L>0 is known. The restriction is equivalently that the local chemical Hessian field L is uniform and calibrated. All readouts are in linear response and use normalized volume inner products; surface input is b(v)=v(R) with the matching normalized total flux. A spring has traction −s u(R)/R, dimensionless in the geometric factor only (s has stress units). The contact/electrical contributions are identical at all settings.

The radial formula gives H_s=L I+λ_s β⊗β, λ_s=−C₀+9Ks/(3K+s). Thus s=4G gives a neutral reference with H=L I. Take any two distinct higher settings, with known positive λ₁,λ₂. This avoids needing to infer the sign of the denominator in the formulas below.

## Exact inversion

Let M be the radial Neumann mobility operator, nonnegative, and define Q_p=(I+(L/p)M)^−1 for p>0. Set F(p)=b(Q_pβ), G_p=⟨β,(I−Q_p)β⟩. Subtract the neutral terminal transfer at the same p from each of the two loaded transfers: ΔZ_i=Z_i−Z_*. The inverse formula for H_s and then the radial terminal form give

    p ΔZ_i = λ_i F(p)²/[1+(λ_i/L) G_p].

For example H_s^−1=L^−1 I−λ_s β⊗β/[L(L+λ_s ||β||²)], and the neutral inverse form on L² is (L/p)Q_p, directly yielding the identity. At every p with F(p)≠0 the intercept in λ of λ/(p ΔZ) is 1/F², so two loaded settings recover F² (and the slope recovers G_p). A zero trace at all frequencies can occur only for β=0, as seen below. Isolated zeros are handled by analytic identity, not noisy division.

Positive-real F is real analytic, and equality of its square for two profiles implies F is the same up to a *single global sign*: the product of the sum and difference is identically zero and analytic functions have isolated zeros unless identically zero. To see F recovers β itself, expand in the orthonormal radial Neumann Laplace eigenfunctions φ_j; write ν_j=Lm times their eigenvalues. All nonzero radial eigenvalues are simple, and φ_j(R)≠0, since a nonzero radial second-order ODE solution with both zero value and zero prescribed Neumann derivative at R is impossible. The constant mode also has nonzero boundary value. The resolvent continuation of Q_p=p(p+LM)^−1 from L² into radial H¹ is meromorphic away from the known poles; its p=0 extension is the constant projection. Boundary trace is continuous on the radial H¹ space for R>0 (restrict to an outer collar). The residue of F at −ν_j for j≥1 is −ν_j φ_j(R)⟨β,φ_j⟩; the limiting value at p=0 gives the constant coefficient. Thus the two profiles coincide up to global sign in L². Without the sign convention β↦−β is physically indistinguishable in these electrical experiments, while β≥0 fixes it. This spectral proof uses the isolated radial spectrum; it does not claim that a single boundary measurement reconstructs nonradial heterogeneity or unknown L,m.

The exact continuation and analytic square-root step can be unstable under noise. This result does not supply a cost or accuracy for recovery from finitely sampled spectra. Run python3 check.py and compare stdout with replay.txt; the finite rational modal illustration checks the algebra, not the function-space uniqueness.
