# Two overlapping removal directions recover the entire graded modulus and residual stress

Author self-check. Two **matched** specimens obey the same scalar depth-dependent unit-width linear beam/eigenstrain model, measured with opposite-face layer removals. Each retains at least a fixed fraction τ>0 of original depth, so neither specimen is taken near vanishing thickness. Pure-couple rigidity increments and free-release curvature are measured; no axial strain or neutral-axis observation is required. This is not an instruction to destructively test a particular specimen, a claim that real coupons match, or a tensor/finite-plate experiment. Relevant primary context: [layer-removal curvature and error](https://doi.org/10.1016/j.ijmecsci.2006.07.002), and [graded elastic profile reconstruction with independent tests](https://www.researchwithrowan.com/en/publications/through-thickness-elastic-profile-determination-of-functionally-g/).

In the [one-direction cutoff result](../graded-removal-depth-cutoff-gauge/README.md), a stopped bending scan could hide the modulus even on measured depths. **Two opposing scans with strictly positive overlap, 0<τ<1/2, eliminate that ambiguity**. The proof recovers the absolute axial stiffness and centroid from data in the overlap, rather than taking a thickness-to-zero limit. Under uniform positive C^α modulus and C^α stress priors, 0<α≤1, the joint worst-case uniform error order from ε-uniform errors in the two rigidity and curvature traces is ε^(α/(1+α)) for fixed τ and fixed overlap cuts. No uniform guarantee is made as overlap shrinks to zero.

## Recovering the missing absolute stiffness and neutral axis

Write D_L(t) for rigidity of [0,t], D_R(t) of [t,1], D_0 for full-section rigidity, and A_L,A_R and μ_L,μ_R for their axial stiffnesses and weighted centroids. A_0=A_L+A_R and μ_0 is the entire centroid. On τ<t<1−τ, both rigidities are measured. Their derivative and combination identities are

    p=√D_L′(t)=√E(t) (t−μ_L),
    q=√(−D_R′(t))=√E(t) (μ_R−t),
    Δ=D_0−D_L−D_R=(A_L A_R/A_0)(μ_R−μ_L)^2>0.

The last is the within-plus-between weighted variance decomposition. Put θ=A_L/A_0 and z=q/(p+q). Since A_L′=E,

    θ′=K(t) θ(1−θ),        K=(p+q)^2/Δ.

Fix a reference cut t_* in the overlap, and set Θ(t)=exp(∫_(t_*)^t K(v)dv). Then θ=λΘ/(1+λΘ) for some λ>0. Use μ_0−t=(z−θ)(μ_R−μ_L) to obtain an explicit **linear calibration**:

    f(t)=z sqrt(Δ)/sqrt(Θ),   g(t)=(1−z) sqrt(Δ) sqrt(Θ),
    μ_0−t=c_1 f(t)−c_2 g(t),
    c_1=1/sqrt(A_0 λ),       c_2=sqrt(λ/A_0).

Any three distinct interior overlap cuts determine μ_0,c_1,c_2. To prove nondegeneracy, the true f,g are positive constant multiples (with known symbolic factors √λ/√A_0 and 1/√(λ A_0)) of U_R=∫_t^1 (x−t)E(x)dx and U_L=∫_0^t(t−x)E(x)dx. Their second derivatives are the same strictly positive E(t); their difference is B_0−tA_0, a linear function of nonzero slope. Thus the sample determinant reduces by column operations to that for 1,t,U_L. Strict convexity makes the differences of consecutive secant slopes positive for **any three distinct ordered cuts**, proving the claim. The recovered parameters are A_0=1/(c_1c_2), B_0=A_0 μ_0, λ=c_2/c_1.

## Depth recovery without thin retained sections

With A_0,B_0 known at the whole-section endpoint, solve the [calibrated bending ODE](../graded-removal-bending-calibration/README.md) backwards for the left scan on [τ,1] (no singular small-thickness limit). Solve the same equation in the reflected coordinate for the right scan, where the original first moment is A_0−B_0. These recover E on [τ,1] and [0,1−τ] respectively, covering the whole original specimen. Use each free curvature trace with the corresponding known E and self-balanced original reference in the earlier first-order stress reconstruction, starting at full-section retained thickness in each direction. This recovers σ on the same two ranges and hence everywhere. No extrapolation below a one-sided cutoff is being used.

## Stability and sharpness under the stated priors

With τ and three distinct interior calibration cuts fixed, both D derivatives are uniformly C^α on the retained thickness intervals (positive C^α profiles suffice). Regularized one-sided/local differences give uniform derivative error δ=O(ε^(α/(1+α))). On the compact integration interval containing the three overlap cuts, p,q,Δ are uniformly bounded away from zero by E bounds and geometric margins. Thus the square roots, logistic primitives and finite evaluation vectors change by O(δ). The calibration matrix has determinant uniformly bounded away from zero for this class: after the indicated column transformation to 1,t,U_L, the secant-slope gap is bounded below by integrating E_min between the fixed distinct cuts; all normalizing factors have positive bounds from the geometric mass ratios at t_*. Hence A_0,B_0 are stable to O(δ). The ODE on retained thickness ≥τ has bounded coefficients with positive denominators and inherits O(δ) profile error by finite-interval continuous dependence. The free release stress reconstruction uses one b′ on these same intervals, and b′ is uniformly C^α from the constitutive priors and positive thickness. Its O(δ) differentiation error plus the modulus error gives full-depth stress error O(δ). Equivalently compare two compatible curves in the same data ball; no prescription to differentiate raw tabulated noise without regularization is given.

For a matching lower bound keep E fixed and perturb the zero balanced residual stress by a smooth compact interior bump of width l, height l^α, with zero zeroth and first stress moments. For both release directions the curvature difference is exactly zero when the prefix/suffix is wholly outside or wholly includes the support, and O(l^(1+α)) otherwise because the retained thickness is ≥τ. The stiffness traces are exactly unchanged. Thus a common noisy observation hides a stress difference of size l^α; use l≈ε^(1/(1+α)). For the modulus alone the same lower exponent follows from a three-moment-zero stiffness bump at zero residual stress. These lower bounds are independent of any claim about physical coupon matching.

Run `python3 check.py | cmp - replay.txt` for exact moment identities and the overlap calibration on a synthetic constant-modulus specimen. The analytic result covers varying positive moduli and is not a numerical fit.
