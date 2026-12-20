# Exact identifiability and a blind manifold for symmetric mixed-conductor contacts

Author-checked research note; not peer reviewed. The forward class is a deliberately restricted, linear, electroneutral, one-dimensional two-rail transmission line. The circuit idea is classical (see [Jamnik and Maier, 2001](https://doi.org/10.1039/B100180I) and [Jamnik, 2003](https://doi.org/10.1016/S0167-2738(02)00183-2)); the result here is an explicit inverse characterization for these terminal conditions, not a claim about general electrochemical impedance.

A slab of length L and normalized area has ionic/electronic conductivities σᵢ,σₑ>0, uniform chemical capacitance c>0, and at each identical electrode a pair of frequency-independent contacts Rᵢ,Rₑ>0 connecting the respective rails to the common electrode. Define S=σᵢ+σₑ, t=σᵢ/S, A=S t(1−t), Q=Rᵢ+Rₑ, a=Rₑ/Q, Rₚ=Qa(1−a), D=A/c. Then the full impedance has the form

    Z_L(s)=L/S+2Rₚ + 2g b_L(s)/(1+u b_L(s)),
    b_L(s)=tanh[(L/2)√(s/D)]/√(s/D),
    g=(a−t)²/A,    u=1/(AQ).

The data have the following exact identifiability:

1. If a=t, **all frequency and all thickness data are purely resistive**, with no information on D or the ionic fraction t beyond the known S and Rₚ. For any t∈(0,1) and c>0, choose Q=Rₚ/[t(1−t)] and a=t. Both species carry current, but the chemical mode is not excited by the terminal port.
2. If a≠t, one full spectrum identifies D,g,u and its high-frequency intercept, but leaves a one-parameter positive family of physical parameters. Two distinct thicknesses with **the same contacts, conductivities and chemical capacitance** identify all parameters up to the unavoidable swap of ionic and electronic labels in this symmetric model.
3. Near matching, fixing S,t,c,Rₚ while changing the contact split makes the entire dispersion uniformly quadratic in |a−t|. So absence of an obvious chemical arc is not a quantitative verification that either carrier is absent.

### Forward equations

With rail potentials Uₑ,Uᵢ, set v=Uₑ−Uᵢ and W=(σₑUₑ+σᵢUᵢ)/S. Conservation gives total current J, W′=−J/S and v′=(jᵢ−tJ)/A. Chemical capacitive exchange gives v″=(s/D)v. As the contacts are the same at both ends, v is antisymmetric about L/2; both ends have the same ionic current and v(0)=−b_L v′(0). The left terminal condition gives v(0)=Q jᵢ(0)−RₑJ, hence v′(0)=(a−t)J/(A+b_L/Q). The left terminal minus W(0) is RₚJ+(t−a)v(0), and the mirror term adds the same drop at the right terminal. This gives Z_L exactly.

### Reconstruction

For g>0, let Y=Z_L−Z_L(∞). Then on the positive real Laplace axis

    1/Y(s) = u/(2g) + √s coth[(L/2)√(s/D)]/(2g√D).

The asymptotic slope in √s is B=1/(2g√D), the asymptotic intercept is J₀=u/(2g), and 1/Y(0)−J₀=1/(gL). Thus a single full analytic spectrum identifies the three response invariants. Exact noise-free data on an open imaginary-frequency interval also determine these limits by analytic continuation; this is uniqueness, not stable numerical extrapolation. Two thickness intercepts identify S and Rₚ. Set γ=gS and r=RₚuS. The physical unknowns satisfy

    (a−t)²=γ t(1−t),     a(1−a)=r t(1−t).

With sign ε=sign(a−t), these imply (r−1+γ)/√γ=ε(1−2t)/√[t(1−t)]. The right side with fixed ε is strictly monotone from one infinite sign to the other. Thus there is a unique t and then a=a(t) per sign; the two outcomes exchange rail labels. Positivity a∈(0,1) follows from the second identity. Recover Q=1/(uA), c=A/D, and the contacts and conductivities by splitting their sums. For one thickness pick any S>L/Z_L(∞), take Rₚ=(Z_L(∞)−L/S)/2, and run the same reconstruction; all positive choices produce precisely the same full spectrum.

For Re s≥0 the function b_L has nonnegative real part and |b_L|≤L/2: expand tanh(z)/z in its elementary positive partial fractions over the odd squared rates, evaluated at z=(L/2)√(s/D). This is also the matched Neumann-to-Dirichlet response of the half-interval diffusion problem. Therefore |Z_L−Z_L(∞)|≤g L. If Rₚ is held fixed, the matched reference and the small-mismatch specimen have the same high-frequency intercept for every L. The O((a−t)²) bound is uniform over the measured frequency axis, not just about s=0.

### Scope and reproducibility

The proof excludes double-layer capacitance, space charge, asymmetric endpoints, side reaction, and contact parameters changed by fabrication of the different thicknesses. The matched condition is for two finite partial contacts, not ideal blocking. Literature reports additional microscopic contact resistance in blocking experiments ([Pham and Jacobson](https://www.cambridge.org/core/journals/mrs-online-proceedings-library-archive/article/abs/measurement-of-partial-conductivities-in-mixed-conductors-using-blocking-electrodes/6DAB813721B7A6C84E9276CF6A2899BE)); this work does not re-interpret those data. Compare also the measurement caveats in [The Transport Number, 2026](https://doi.org/10.5796/electrochemistry.26-00075). To apply the model, separately verify shared interfaces across thickness, calibrate area and absolute impedance, and enforce the intended electrode carrier selectivity if labels must be distinguished.

Replay: python3 check.py | cmp - replay.txt. The checker verifies an exact rational reconstruction instance and two chemically distinct, exactly matched purely resistive specimens.
