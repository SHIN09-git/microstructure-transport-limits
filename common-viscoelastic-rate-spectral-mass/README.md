# A common local relaxation rate retains an exact effective mass and can create only slower modes

Author-checked research note; not peer reviewed. Quasistatic linear viscoelastic homogenization, without inertia. The spectral link between internal mechanical fields and effective memory is classical, e.g. [Cherkaev](https://doi.org/10.1098/rsta.2019.0106). This note isolates the exact mass at one common local rate and the entirety of the slower mass using three static homogenizations, for general tensor coefficients and compatible strain subspaces.

Take a period cell with symmetric coercive relaxed tensor C and nonnegative bounded relaxation-amplitude tensor M, and use local Laplace–Carson stiffness

    C_local(s) = C + [s/(s+r)] M,       r>0 constant.

Use the usual affine-plus-compatible-fluctuation minimum defining the effective static tensor, denoted by H(·), allowing a nonnegative degenerate coefficient via an infimum. For any prescribed load E the effective relaxation has a nonnegative spectral decomposition:

* Its atom at the **intrinsic rate r** has mass E:H(M):E.
* All additionally generated nonzero mass lies at **strictly slower rates** r/(1+λ), with λ in the spectrum of a compressed relative-amplitude operator. In particular if a C≤M≤b C, positive rates in this additional measure lie in [r/(1+b),r/(1+a)] intersected with (0,r). When a=0, they may accumulate at r, but they add no atom there.
* The total slower mass is exactly E:[H(C+M)−H(C)−H(M)]:E. It vanishes precisely when the relaxed corrector is also stationary for M in that loading.

No finite element discretization, spatial scale or arbitrary frequency cutoff enters these statements.

### Compression derivation

On the closed compatibility fluctuation space V use the C-weighted field inner product. Let u₀=E+v₀ be the C-relaxed minimizing strain, and P the C-orthogonal projection onto V. Define T=P C^{-1}M|_V and g=P C^{-1}M u₀. The bounded self-adjoint operator T lies between aI and bI if the above Loewner bounds hold. For t≥0 the compatible correction to u₀ under C+tM is −t(I+tT)^{-1}g. Its minimized energy is

    f(t)=f(0)+t m−t²∫ (1+tλ)^{-1} dμ_g(λ), 
    m=∫cell u₀:M:u₀,

where μ_g is the spectral measure of T on g. Minimizing the same quadratic form for M alone over u₀+V gives

    E:H(M):E = m−∫ λ^{-1}dμ_g(λ).

This formula is valid for semidefinite M: taking approximate minimizers −(T+εI)^{-1}g and completing the quadratic in spectral coordinates gives the infimum, and nonnegativity ensures no atom at zero for μ_g and a finite inverse moment. It is not necessary to attain an M-only minimizing strain.

Now t=s/(s+r). The identity
     
    t²/(1+λt) = t/λ − s/[λ(1+λ)(s+r/(1+λ))]

gives a common-rate coefficient H(M) and a nonnegative slower measure which is the pushforward of dμ_g/[λ(1+λ)]. First derived for positive real s, the expression identifies the causal analytic transfer and hence the usual relaxation spectrum. Evaluation at s→∞ gives the total slower mass as the stated static gap. Linear dependence of g on E and polarization give the Loewner and matrix-valued version. The gap is zero just when g=0, the M Euler stationarity condition for u₀. When M is coercive this is equality of the two minimizing strain fields.

### Exact laminate

In a scalar equal-layer laminate take C=1 in both layers and M=1,3, with r=1. Normal loading gives
     
    f(t) = (1+4t+3t²)/(1+2t),
    f(s) = 1+(3/2)s/(s+1)+(1/6)s/(s+1/3).

The intrinsic mass 3/2 equals the effective harmonic mean of M, and the slower mass 1/6 is the non-additivity of the static harmonic means. Tangent loading gives f=1+2t and no added memory. This is a model example; the broader experimental literature has different local rheology and real frequency limits.

Replay: python3 check.py | cmp - replay.txt.
