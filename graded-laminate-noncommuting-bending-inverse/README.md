# Recovering noncommuting depthwise laminate stiffness matrices from pure bending scans

Author self-check. An ideal classical lamination model with membrane force free to relax, uniform generalized curvature, unchanged depthwise material after removal, and a fixed strain/traction basis. See [NASA's classical thin lamination report](https://ntrs.nasa.gov/api/citations/19860001446/downloads/19860001446.pdf) and [an experimental study of laminate coupling](https://www.sciencedirect.com/science/article/abs/pii/S0263822319341741) for forward ABD context. This is not a tensor tomography result for arbitrary constrained boundary fields, not an experimental proof, and recovers only the **in-plane reduced layer stiffness** represented in the chosen classical laminate model, not full three-dimensional moduli. The essential advance relative to the [scalar bending theorem](../graded-removal-bending-calibration/README.md) is that the matrices may be noncommuting at different depths; scalar eigenmode inversions or known principal axes are not assumed.

Let Q(z) be the symmetric positive definite reduced stiffness matrix, uniformly bounded above and below, and known only via an exact calibrated trace of free-membrane bending matrices for retained layers [0,t]. Set A(t)=∫Q, B(t)=∫zQ, C(t)=∫z²Q and D=C−B A^(−1)B. Applying independent pure-moment vectors and observing full curvature gives D, with zero membrane resultants. If instead only each along-moment scalar compliance is measured, q^T D^(−1)q on a spanning set of rank-one q q^T (d(d+1)/2 suitable directions in dimension d) determines D^(−1) by polarization. Merely the d coordinate compliances do not determine off-diagonal entries.

## Matrix inverse without commuting factors

Write U=tA−B, symmetric positive definite for t>0. Direct differentiation, maintaining matrix order, yields

    D′ = U A^(−1) Q(t) A^(−1) U,
    Q(t)=A U^(−1) D′ U^(−1) A.

Define a=A/t, u=U/t², d=D′/t² and v=log t. Then

    u_v=a−2u,     a_v=a u^(−1) d u^(−1) a−a.

If Q has a positive definite right limit Q_0 at zero (as for continuous grades or a finite stack with an initial constant lamina), then D/t³→Q_0/12 and (u,a,d)→(Q_0/2,Q_0,Q_0/4). The derivative of a u^(−1) d u^(−1) a in (u,a) at those matrices is **−4 δu+2 δa**, with the factors canceling in place; this is independent of eigenvalues/eigenvectors of Q_0. Thus the linearization on each symmetric coordinate pair is the same stable 2×2 J_0 as in the scalar theorem. The previous positive Lyapunov matrix, tensored with the Frobenius inner product on symmetric matrices, works unchanged. For two solutions with the same data, the difference satisfies the averaged-linearization equation, tends to zero as v→−∞, and the strict Lyapunov estimate forces it identically zero near that endpoint. Beyond any positive t, the ODE is locally Lipschitz in the positive state matrices; propagation is valid even if d is only essentially bounded so it enters as a Carathéodory time dependence. This proves Q is recovered almost everywhere under the stated bounds and right limit, even when some interior layers have jumps. No applying scalar inverses to pointwise eigenvalues is involved.

Under uniform C^α and ellipticity priors, 0<α≤1, the normalized bending trace D/t³ gives the sharp conditional stability exponent α/(1+α) for uniform absolute perturbations of the full trace. Indeed (D/t³)_v=d−3D/t³ is uniformly C^α, derivative interpolation gives exactly the same bound for d, and the matrix forced-Lyapunov argument is identical: the operator Jacobian tends uniformly to J_0 on symmetric-coordinate pairs when data are close, and then finite-interval estimates extend stability. Matrix inversion and multiplication are Lipschitz on the inherited compact positive sets, so the constitutive formula transmits the same error. The matching lower bound is embedded by a compact interior diagonal perturbation of one scalar modulus with its first three moments zero. Full SPD frame calibration is assumed; this does not turn the theoretical moment protocol into a reliable single load case in an unknown apparatus.

## Residual membrane stress vector

Let S0,S1 be the zeroth and first depth moments of residual in-plane stress vector σ(z). If b(t) is the free-release curvature vector, write q=A^(−1) S0. Equilibrium gives S1−Bq=−D b, so

    q′=−U^(−1)(D b)′,     q(1)=0,     σ=(Aq)′.

This recovers the stress vector from curvature and the identified Q. The [normalized joint-noise proof](../graded-removal-joint-sharp-stability/README.md) also extends in matrix order: put w=D/t³, p=t b. In log thickness,

    q(v)=−u^(−1)w p(v)+∫_v^0 u^(−1) a u^(−1)w p(z) dz,    σ=Q q+a q_v.

Indeed u_v=a−2u and the derivative of u^(−1) is −u^(−1)u_v u^(−1). Under a C^α stress prior, ||p||=O(t^α) because the affine release curvature annihilates any constant eigenstrain vector; its log derivative is C^α by the normalized moment formulas. The same min(ε,C exp(αv)) integrability and derivative bound give the same joint sharp exponent for noisy matrix w plus vector p. The tested in-plane dimension is finite throughout.

If Q(z) commute in a fixed orthonormal basis, the [opposed cutoff method](../graded-removal-two-sided-overlap/README.md) can be applied coordinatewise with full bending data (a measured matrix with simple spectrum can identify that basis when the prior of joint diagonalizability is valid). This note **does not** prove the same finite-cutoff rescue for noncommuting Q; the full matrix trace down to the anchored endpoint is used in the main theorem.

Run `python3 check.py | cmp - replay.txt` for the ordered derivative/inverse identity on a genuinely noncommuting rational example and the block Lyapunov algebra. All model and noise qualifications above apply.
