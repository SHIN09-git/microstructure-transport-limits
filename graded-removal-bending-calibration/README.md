# A calibrated bending trace resolves the graded layer-removal gauge

Author self-check. Same one-dimensional linear beam and pristine layer removal assumptions as the [joint strain/curvature counterexample](../graded-removal-strain-curvature-gauge/README.md); no new eigenstrain during removal, elastic reloading only, and no experimental apparatus claim. [Through-thickness graded elastic profiling](https://www.researchwithrowan.com/en/publications/through-thickness-elastic-profile-determination-of-functionally-g/) uses independent tensile and bending tests on sectioned layers. Here the new theorem concerns an exact **single pure-moment response trace** across retained thicknesses, with the neutral axis unknown and changing. It is not an assertion about nondestructive full plates or data in that work.

At every t>0, in addition to free residual curvature b(t), apply a known pure end couple and measure the incremental curvature. Linear beam equilibrium gives the independent bending rigidity

    D(t)=C(t)−B(t)^2/A(t)>0,
    Δb(t)=moment/D(t),
    D′(t)=E(t)[t−B(t)/A(t)]².

The changing neutral axis B/A is not separately measured. We prove D determines any strictly positive continuous E on [0,1]; the already-measured free curvature then determines the self-balanced residual stress. Moreover the optimal uniform modulus recovery error from uniform error ε in D/t³ is ε^(α/(1+α)) on a fixed uniformly positive C^α prior, 0<α≤1. This noise statement is for the **modulus**, not automatically for the residual stress.

## Exact injectivity without assuming the neutral axis known

Set U=tA−B, u=U/t², a=A/t, d(t)=D′(t)/t². In logarithmic thickness v=log t the two scalar relations are

    du/dv=a−2u,   da/dv=d(t)(a/u)^2−a,   E=d(t)(a/u)^2.

As t↓0, D/t³→E(0)/12, u→E(0)/2, a→E(0), d→E(0)/4. Any two positive continuous candidates with the same D therefore have the same endpoints in (u,a) at v=−∞. The difference satisfies Y′=J(v)Y with J obtained by averaging the Jacobian along the segment between their two states. As v→−∞ it tends to

    J_0=[[-2,1],[-4,1]],
    Q=[[19/4,−9/4],[-9/4,7/4]],   J_0^T Q+Q J_0=−I,   Q>0.

Hence at all sufficiently negative v, (Y^T QY)′≤−c Y^T QY for a positive c. Since Y is bounded as v→−∞, integrate from that endpoint to get Y=0 on an initial half-line; ordinary uniqueness of the nonsingular positive-u ODE extends equality up to t=1. This uses the regular forward decay in log thickness, not an unproved selection of initial data for a singular ODE. The curvature data then recover stress: with F_0=S_0/A, differentiation of S_1−(B/A)S_0=−D b gives

    F_0′(t)=−(D b)′(t)/(tA−B),  F_0(1)=0,
    σ(t)=(A F_0)′(t).

The integral follows down from t=1 and the physical stress determines the limiting endpoint. The equality statement does not identify below a strictly positive measurement cutoff.

## Optimal modulus stability for normalized bending data

Under common lower/upper bounds on E and a common modulus of continuity, the same difference-ODE proof gives

    ||E_1−E_2||∞ ≤ C ||(D_1′−D_2′)/t²||∞.

Indeed let the right-hand data error be δ. The limits above imply |E_1(0)−E_2(0)|≤4δ. For small δ and t below a uniform t_0, the averaged Jacobian with one d held fixed stays close to J_0; changing d adds a forcing (0,(d_1−d_2)(a_2/u_2)^2) bounded by Cδ. The Lyapunov inequality is (Y^T QY)′≤−c Y^T QY+Cδ² there, so boundedness at v=−∞ gives O(δ) state error. On [t_0,1] the denominators u are uniformly bounded below and standard finite-interval estimates give the same order. Finally E=d(a/u)^2 gives the claimed estimate. Larger δ can be absorbed into the constants because E is a priori bounded.

Let w=D/t³. In logarithmic thickness, w_v=d−3w. On a uniform C^α prior for E, the normalized moments a=∫_0^1 E(tz)dz, u=∫_0^1(1−z)E(tz)dz and w (the corresponding centered variance) and d=E(t)(u/a)² are uniformly C^α, also after t=exp(v). Thus a backward difference of step ℓ for w_1−w_2 bounds the derivative difference by C(ε/ℓ+ℓ^α) if ||w_1−w_2||∞≤ε. Setting ℓ≈ε^(1/(1+α)) proves the upper conditional modulus. A constructive interpretation is selection of a compatible profile within the data ball; no noise amplification claim is made for arbitrary unregularized differentiation.

For sharpness perturb a constant E by η ℓ^α times a fixed smooth compact bump of rescaled width ℓ in an interior depth range, with its first three polynomial moments exactly zero (use a third derivative bump). Moduli stay positive and C^α norms uniform. D is unchanged outside that thickness window (moments match), and inside, |ΔD|≤C ℓ^(1+α) because the changes of each section moment are that small. Since the window is bounded away from zero, this also bounds |Δw|. The modulus profile difference has size c ℓ^α. With both residual stresses zero, the free-release traces themselves also match, so midpoint measurement noise gives the matching lower exponent for joint measurements.

In ideal elasticity one can choose the known applied moment proportional to t³; then its incremental curvature equals a constant divided by w, and w is uniformly bounded away from zero and infinity by E bounds. That turns normalized bending error into a natural absolute curvature error in this model. This is not a claim that real specimens can be thinned all the way to zero or that an instrument can scale loads without error.

Run `python3 check.py | cmp - replay.txt` for the exact Lyapunov certificate and algebraic bending/stress examples. The trace theorem and sharp rate proof above remain separate from experimental verification.
