# Three Poisson readings certify an all-direction planar auxetic tolerance

Author-checked elastic-compliance theorem; not independently reviewed or measured. Motivated by [A seamless auxetic substrate with a negative Poisson's ratio of −1](https://doi.org/10.1038/s41467-024-51516-1), which reports an unperforated film with measured and simulated near-limit response. This note is a mathematical readout rule for a fixed homogenized planar elastic compliance under uniaxial **stress**. It neither reinterprets their measurements nor equates plane stress and plane strain; the correct effective in-plane compliance for the test must first be identified. No isotropy assumption is imposed.

For any symmetric positive definite planar compliance, take uniaxial Poisson readings with longitudinal directions 0°, 60°, 120°, each with its own perpendicular transverse direction. If each measured true value satisfies ν≤−1+δ and 0<δ≤1/9, then every direction satisfies

    |1+ν(θ)|≤3δ.

The factor 3 is asymptotically sharp, even at the level of positive definite compliance tensors. Two readings cannot give any vanishing worst-case all-direction error as their readings approach −1, regardless of their chosen directions. This is an optimal count within this scalar-readout model, not a guarantee about finite-sample boundary effects or experimental noise. If certified per-reading errors ε apply, take δ to bound the three actual upper errors, e.g. δ=reported tolerance+ε. The negative values below −1 allowed by the algebra reflect anisotropic compliances, not instability.

## Kelvin-coordinate identity

In the orthonormal basis of symmetric matrices (I, diag(1,−1), e₁⊗e₂+e₂⊗e₁)/sqrt(2), write

    S = [[a, bᵀ], [b,C]],     a>0, C positive definite.

For a uniaxial loading at angle θ set p=(cos 2θ,sin 2θ). The associated longitudinal and transverse stress projectors have Kelvin coordinates (1,p)/sqrt(2) and (1,−p)/sqrt(2). If c(p)=pᵀ C p and b(p)=b·p, then

    ν(p)=−[a−c(p)]/[a+2b(p)+c(p)],
    r(p):=1+ν(p)=[2c(p)+2b(p)]/[a+2b(p)+c(p)].

The denominator is strictly positive. This also gives the exact sign-only criterion: all directions are auxetic in the weak sense ν≤0 precisely when a≥λ_max(C). At target tolerance δ, a measured test is equivalent to (2−δ)c(p)+2(1−δ)b(p)≤δ a.

## Three trine directions

The requested physical angles give unit Kelvin directions p_i forming a trine. Define C'=(2−δ)C/(2δa) and b'=(1−δ)b/(δa). The tests state c'_i+b'·p_i≤1/2. Sum the three inequalities: Σp_i=0 and Σp_ip_iᵀ=(3/2)I, so tr C'≤1. Also b'·p_i≤1/2 separately since C'≥0; the intersection of these three halfplanes is an equilateral triangle with vertex radius one, so ||b'||≤1.

The sharper bound c'(p)+b'·p≤3/2 holds for every unit p. In the sector between two adjacent p_i, rotate its bisector to the x axis and write p=(u,v), u∈[1/2,1]. Then p=λ₁ p₁+λ₂ p₂ with λ₁=u+v/sqrt(3), λ₂=u−v/sqrt(3), both nonnegative. The two tests yield

    c'(p)+b'·p ≤ u+tr(C'[ppᵀ−λ₁p₁p₁ᵀ−λ₂p₂p₂ᵀ]).

The matrix in brackets is ≤(1/2)I: subtracting it from (1/2)I gives first diagonal entry (1−u)(u+1/2), second u²+(3/2)u−1/2, and determinant (1−u)(4u²+2u−1)/2, all nonnegative. The right-hand side is thus at most u+(1/2)tr C'≤3/2.

To convert to the finite tolerance claim, write β_C=(2−3δ)/(2−δ) and β_b=(1−3δ)/(1−δ). For δ≤1/9, 0≤β_b≤β_C≤1. Therefore

    (2−3δ)c+2(1−3δ)b(p)
       =2δa[β_b(c'+b'·p)+(β_C−β_b)c']
       ≤δa[β_b+2β_C]≤3δa.

This is equivalent to r(p)≤3δ. Also c≥0 and |b(p)|≤δa/(1−δ), so r(p)≥−2δ/(1−3δ)≥−3δ. This proves both sides.

## Sharpness and necessity

At the sector bisector p=(1,0), the extremizing rescaled values are C'=diag(1,0), b'=(1/2,0); all three test constraints hold with equality while c'+b'·p=3/2. For actual SPD choose C'=(1−δ)diag(1,0)+(δ/4)I, b'=(1−δ)(1/2,0), set a=1 and undo the scaling. Convex averaging preserves the test inequalities, the shear eigenvalues are strictly positive, and the Schur complement a−bᵀC^(-1)b stays positive for small δ. Then r at the bisector divided by δ tends to 3.

For two distinct nonantipodal Kelvin test directions choose fixed C=cI with c>0 small and b with b·p_i=−c at both (solve the two dot products). This has ||b||=O(c) and is SPD with a=1 if c is small. Both readings are exactly −1, yet elsewhere r>0 by a fixed amount (choose a direction with b(p)≥0). If the points are antipodal, choose b=0 and a=1, with C tending to zero along the tested line but fixed positive along its perpendicular; the two readings tend to −1 while that latter direction does not. Coincident tests carry no extra information and are covered by the same construction. The analog for three-dimensional stress directions is not asserted.

Run python3 check.py and compare replay.txt. The rational check verifies the bisector sharpness family, the sector determinant identity at rational u, and antipodal blindness. It is not a simulation of the reported film.
