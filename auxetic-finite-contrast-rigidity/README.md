# The best possible all-direction auxetic tolerance at finite elastic contrast

Author-checked effective-compliance theorem, not independently reviewed or measured. It complements the [small-readout certification](https://github.com/SHIN09-git/microstructure-transport-limits/blob/9323a3c5d47003508253c2c3375eb3e91b9984c3/auxetic-six-spatial-readings/README.md). Motivating discussions of nearly dilational effective media include [Milton, J. Mech. Phys. Solids (1992)](https://doi.org/10.1016/0022-5096(92)90063-8) and [Bückmann et al. (2014)](https://doi.org/10.1088/1367-2630/16/3/033032). We discuss strictly positive definite tensors; voids, ideal hinges, loss of stiffness, and specific manufacturable cores are outside the theorem.

Let S be a symmetric positive definite compliance on d-dimensional symmetric stresses, d≥2 and condition number at most κ≥1 in the Frobenius (Kelvin) convention. Let r(n,m)=1+ν(n,m) for ordered perpendicular unit vectors under uniaxial stress. Then

    inf_(cond S≤κ) sup_(n⊥m) r(n,m)
    = inf_(cond S≤κ) sup_(n⊥m) |r(n,m)|
    = d/(κ+d−1).

Up to multiplication by a positive scalar, this minimum is attained only by the exactly isotropic compliance with hydrostatic eigenvalue κ and all deviatoric eigenvalues one. This is a tensor-space optimization, not a claim that this effective tensor is realized by a specified pair of phases. Moreover for fixed κ>1 the near optimizer is quantitatively rigid: if I≤S≤κ I and sup r exceeds the optimal value by at most ε, then ||S−S_*||≤C_(d,κ) ε as ε→0, including all hydrostatic/deviatoric coupling entries. No isotropy prior is used.

## Rotational averaging and the exact optimum

Let e₀=I/sqrt(d), let a=S(e₀,e₀), decomposed deviatoric block C and offdiagonal b, and let c=tr(C)/q with q=d(d+1)/2−1. A bound r(n,m)≤R becomes a *linear* compliance inequality

    S(N,N−M)−R S(N,N) ≤0,

where N=n nᵀ, M=m mᵀ, with positive denominator. Its direction-uniform validity is preserved by rotation and averaging. The rotational average of S is scalar a on the hydrostatic line and scalar c on traces zero, by the standard orthogonal invariance of isotropic quadratic forms on symmetric matrices; its r in every pair is d c/[a+(d−1)c]. Normalizing the smallest allowed eigenvalue to one gives a≤κ and c≥1. Hence R≥d/(κ+d−1). The isotropic tensor a=κ,C=I,b=0 achieves equality and positive r, so also gives the absolute version. Equality requires a=κ,c=1; the lower bound S≥I forces C=I from its trace, and then its positive semidefinite difference S−I forces b=0. For κ=1 the tensor is already scalar and the statement is immediate.

## Linear quantitative rigidity

Put R=d/(κ+d−1)+ε with ε sufficiently small that R<1, and q as above. The averaged bound implies

    κ(c−1)+(κ−a) ≤ κ(κ+d−1) ε,

by subtracting d/(κ+d−1) from the isotropic average formula and using a+(d−1)c≤dκ. Since C−I is positive semidefinite, ||C−I||≤q(c−1), so both diagonal blocks are already O(ε) close.

For the coupling use N=e₀/sqrt(d)+P and D=N−M, with P trace-free. Substituting the blocks in the pointwise inequality and subtracting the optimum isotropic expression gives

    b(D−2RP) ≤ C_(d,κ) ε

uniformly in all pairs. Here C(P,D)=P:D+O(ε)=1+O(ε), C(P,P)=1−1/d+O(ε), and the hydrostatic deviation is O(ε). To bound the norm of b, represent it by a trace-free symmetric matrix B, choose m an eigenvector with eigenvalue λ_min≤0, and average over any orthonormal basis of m⊥ for n. The average of b(D−2RP) is

    |λ_min| [1+(1−2R)/(d−1)].

For d≥3 its bracket is bounded below away from zero (R<1); for d=2 it is ≥1−d/(κ+d−1)>0 if ε≤(1−d/(κ+d−1))/2. As B is trace-free, its Frobenius norm is bounded by a dimensional multiple of |λ_min|. Thus b=O(ε) too. The result is linear, stronger than the square-root estimate one would get from block positive definiteness alone.

## Simple constituent impossibility screen

In a fully dense perfectly bonded mixture of strictly positive isotropic elastic phases with known volume fractions f_i, write a_i>0 and c_i>0 for the constituent hydrostatic and deviatoric **compliance** eigenvalues in Kelvin units. Uniform-strain and uniform-stress trials give the usual Loewner Voigt/Reuss bounds

    (Σ f_i S_i^(-1))^(-1) ≤ S_eff ≤ Σ f_i S_i.

In particular the hydrostatic block average satisfies a≤Σ f_i a_i and the trace-free average c≥1/(Σ f_i/c_i). Hence even without a global condition-number estimate,

    sup r ≥ d/[(Σ f_i a_i)(Σ f_i/c_i)+d−1].

This is an impossibility screen, not an attainable two-material bound; it permits anisotropic effective tensors and may be conservative. The isotropic convention is a_i=1/(d K_i), c_i=1/(2G_i) for bulk K_i and shear G_i. For example an observed all-direction upper tolerance 0.01 in 3D requires effective condition number at least 298 in this convention, regardless of geometric sophistication. This is not a statement about the uncertainties of a particular film.

Run python3 check.py and compare replay.txt. The checker verifies the optimum formula, contrast threshold and representative averaged inequalities exactly, not a material characterization.
