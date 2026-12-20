# Exactly six scalar Poisson tests suffice in three dimensions

Author-checked elasticity theorem, not independently reviewed or measured. Extends the [planar readout certificate](https://github.com/SHIN09-git/microstructure-transport-limits/blob/92daddf805ba48256d9cfb3aaad1dc101c5fc2a8/auxetic-three-planar-readings/README.md) to an unknown positive definite effective compliance in d≥3. The model assumes homogeneous linear effective response on the representative scale, uniaxial applied stress with a chosen perpendicular transverse readout, and tests on the same specimen/tensor. No elastic isotropy, microstructure or instrument model is assumed. The count concerns scalar Poisson readings; it is not a claim about fewer multichannel stress/strain experiments or recovery of the entire compliance.

Let m=d(d+1)/2. There exist m predetermined ordered orthogonal direction pairs, such that if every reading obeys ν≤−1+δ for small positive δ, then all orthogonal direction pairs obey |1+ν|≤C_d δ for a finite constant depending only on the chosen design. Fewer than m scalar pairs cannot force *any* uniform error tending to zero as their readings approach −1, even if the test tolerances are two-sided. Thus six readings are optimal in three dimensions under this readout model.

## A direction cycle

Use a cyclic sequence n_1,…,n_m with consecutive unit vectors perpendicular. For each i set N_i=n_i n_iᵀ, D_i=N_i−N_(i+1); read longitudinal n_i, transverse n_(i+1). It is enough that the projectors N_i be a basis of symmetric matrices: then their cyclic differences span the trace-free subspace. In d=3, normalize the following integer vectors:

    (1,0,0), (0,1,0), (1,0,1), (−2,3,2), (1,2,−2), (0,1,1).

The closing edge is included. Orthogonality, independence and the quantitative frame bound below follow from direct arithmetic, with exact checks supplied.

For all higher dimensions obtain a new cycle inductively. Choose any old edge and rotate its ends to e₁,e₂. Embed the old space into R^(d+1). Between those ends insert the d+1 new directions proportional to (v_i,1), where v_i are vertices of a regular simplex in R^d with norm sqrt(d) and mutual inner product −1. Orient this simplex so the first vertex is sqrt(d)e₃ and the last has e₃ component −1/sqrt(d) and e₁ component sqrt(d−1/d). Such orientation exists by matching the pair Gram matrix and completing the rotation. First and last are perpendicular to e₁ and e₂ respectively in the needed augmented dot products; all consecutive new augmented vectors are orthogonal. Their projectors are linearly independent modulo the old symmetric block because their cross/last-coordinate projections are positive multiples of the affinely independent vectors (v_i,1). Hence the augmented cycle gives exactly (d+1)(d+2)/2 independent projectors.

## Sufficiency

Use the positive definite bilinear compliance S on symmetric matrices, and let A=S(I,I)>0. Put P_i=N_i−I/d and let C denote the quadratic form S restricted to trace-free tensors, b(D)=S(I,D). With an ordered reading, r_i=1+ν_i=S(N_i,D_i)/S(N_i,N_i). Set T=Σ S(N_i,N_i) and E=Σ C(D_i,D_i). The cycle telescoping identity gives

    E=2 Σ S(N_i,D_i) ≤2δ T.

Since the finite D_i span the trace-free space, their frame operator F=Σ D_i⊗D_i satisfies F≥g I for some g>0. It follows that tr C≤E/g. Using ||P_i||²=1−1/d and the S norm triangle bound gives

    T≤2m A/d² +2m(1−1/d) tr C.

For sufficiently small δ these inequalities imply tr C=O(δ A). Moreover
    b(D_i)/d ≤ δ S(N_i,N_i) − C(P_i,D_i) = O(δ A).
The last estimate uses the O(δ A) trace bound. The D_i sum to zero, so one-sided bounds on all these b(D_i) imply two-sided bounds of the same order; the frame inequality now gives ||b||=O(δ A) on trace-free matrices. For any n⊥m, write N=n nᵀ=I/d+P, D=N−m mᵀ. The numerator S(N,D)=b(D)/d+C(P,D) is O(δ A) uniformly, while S(N,N)≥A/d²−O(δ A). The resulting ratio bound is uniform over all directions.

For a fully explicit, conservative quantitative option in the displayed 3D cycle: g≥1/10 and I=Σ w_i N_i with weights (15,5,20,17,27,12)/32. In the S norm, squared distance between any two N_i is at most (6/4)E: split the cycle into the two paths between them, apply Cauchy–Schwarz on each, and combine the two bounds. The weighted barycenter I/3 gives C(P_i,P_i)≤(3/2)E. Therefore

    sqrt(E) ≤ sqrt(12δ)[sqrt(A)/3+sqrt((3/2)E)].

For δ≤1/72 this yields E≤(16/3)δ A and S(N_i,N_i)≤4A/9. The above one-sided estimate then gives b(D_i)≤21 δ A, because 4/3+16 sqrt(3/2)<21. Since six numbers of sum zero and each ≤u have sum of squares at most 30u², the frame estimate gives ||b||≤365 δ A and ||C||≤(160/3)δ A. For δ≤1/5000 the denominator is at least A/18 in every direction and then |1+ν|≤4800δ. This explicit constant is deliberately loose; the optimal count is six, not the optimal 3D extrapolation factor.

## Necessity for any smaller prescribed test set

Write q=m−1 for the dimension of trace-free symmetric matrices. From the tests define D_i=N_i−M_i, N_i and M_i the two orthogonal projectors. If their span misses a trace-free vector Q≠0, take deviatoric C=Q⊗Q+ε I and b=0 with A fixed positive. Along each tested D_i the numerator tends to zero (the denominator stays bounded below). At an unseen pair of eigendirections of Q, choose n with nonzero eigenvalue and m with a different eigenvalue. Then C(P,D) has nonzero limit, so the unseen reading stays a fixed distance from −1. This is a positive definite sequence.

Otherwise a collection of fewer than m tests spanning the trace-free subspace must consist of q independent differences. Fix any positive definite deviatoric C. Solve the q linear equations b(D_i)/d=−C(P_i,D_i), which are independent, and choose A sufficiently large for the Schur complement to make S positive definite. All tested readings are now exactly −1. But no SPD compliance can have all such readings equal to −1: for a single distinct orthogonal pair, adding the vanishing numerators in opposite orders would give S(D,D)=0. Hence at least one unseen ordered reading differs by a fixed amount. This establishes necessity even under vanishing two-sided test tolerances. No adaptive selection claim is made.

Run python3 check.py and compare replay.txt. It verifies the 3D rational Gram-frame lower bound, the weighted isotropic barycenter, the ordered orthogonality, and the explicit arithmetic constants.
