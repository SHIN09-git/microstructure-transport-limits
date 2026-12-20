# Two finite normal modes separate shear and bulk in a bonded layer

Author self-check. Known thickness d, rigid perfect bonding at the bottom, homogeneous isotropic quasistatic linear viscoelastic material, zero prehistory, shear-free top, no pore-fluid coupling. [Essink et al., Eq. (2.5)](https://doi.org/10.1017/jfm.2021.96) give the classical normal surface kernel; [prior coating work](https://www.sciencedirect.com/science/article/pii/S0257897206014861) already uses indentation to determine elastic coefficients. Our result is an explicit two-finite-mode global injectivity and conditioning certificate, not a new kernel, experimental measurement, or single-punch inversion.

At a positive real Laplace evaluation s the classical correspondence principle uses operational moduli G,K>0 and ν=(3K−2G)/(2(3K+G))∈(−1,1/2). Put q=3−4ν∈(1,7), l=2kd for horizontal mode length k, W=(1−ν)/G. The normal compliance J_k satisfies

    k J_k = W F_l(q),  F_l(q)=N_l(q)/D_l(q),
    N_l(q)=q sinh(l)−l, D_l(q)=q cosh(l)+(l²+1+q²)/2.

**Two finite modes globally suffice.** Use l=7 and 8 across the full positive-bulk/shear domain; if 0≤ν<1/2 is known at the evaluation, use l=3 and 4. Their measured kJ_k ratio is F_a(q)/F_b(q), strictly increasing on the respective q interval. This gives q, hence W from one calibrated amplitude, G=(1−ν)/W and K=2G(1+ν)/(3(1−2ν)). Knowing these two ideal time traces recovers both operational functions on s>0. A guarantee for nonnegative ν at the plateaux is not a substitute for the prior at intermediate s.

The log derivative of F_l is U_l/(N_l D_l), with

    U_l(q)=sinh(l)( (l²+1−q²)/2 )+l(cosh(l)+q).

The numerator of the positive-order test is P=U_a N_b D_b−U_b N_a D_a. Its degree-five terms cancel identically. Exact rational outward enclosures of the hyperbolic functions certify c0,c1,c3>0, c4<0, and c2+R²c4>0 for the remaining polynomial coefficients at R=7 or 3. Thus P>0 for 1≤q≤R. Bounding the positive denominator terms at R verifies d log(F_7/F_8)/dq>10^(−6) and d log(F_3/F_4)/dq>1/3000 on these intervals. These are inverse log-ratio bounds for q, not uniform relative accuracy for K as ν→1/2 and not instrument accuracy.

**Alternative with asymptotic calibrations.** The long-wave intercept gives J_0=d/M, M=K+4G/3, and the half-space amplitude gives W=1/[2G(1−G/M)]. Those can confuse u=G/M and 1−u when both imply K>0. They are already unique if ν≥0 is known. For a genuine twofold case, *any* finite mode distinguishes the candidates q=(1+u)/(1−u), q′=(2−u)/u. Let R_0=1/[u(1−u)], so q q′=1+2R_0, q+q′=2R_0−2. Direct cross-multiplication gives

    F_l(q)−F_l(q′) =
    (q−q′)[(l²/2−R_0)sinh(l)+l(cosh(l)+R_0−1)] /(D_l(q)D_l(q′)).

The linear term in brackets cancels; the coefficient of l^(2j+1) multiplied by (2j+1)! is (j+1)(2j+1)−R_0 for j≥1. The positive K condition for both candidates forces 1/4<u<3/4, hence R_0<16/3<6. Every such coefficient is positive. Unless u=1/2 the difference is therefore nonzero at every l>0. The two-mode design avoids measuring asymptotes in the first place.

For the [exact passive half-space alias at s=1](../indentation-passive-plateau-aliases/README.md), q=5/2 vs 17/8 and F_3/F_4 differs by >1/200. Run `python3 check.py | cmp - replay.txt` for hyperbolic intervals, coefficient separation, inverse derivative bounds and the numerical example. Nothing here identifies an unknown thickness, certifies the bottom boundary of a real film, or replaces an independent spatial calibration.
