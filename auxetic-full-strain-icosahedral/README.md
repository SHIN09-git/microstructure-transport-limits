# Six full-strain load orientations are necessary, and icosahedral axes are optimally conditioned

Author-checked effective compliance result, not independently reviewed or experimentally tested. Unlike the [scalar-Poisson tests](https://github.com/SHIN09-git/microstructure-transport-limits/blob/9323a3c5d47003508253c2c3375eb3e91b9984c3/auxetic-six-spatial-readings/README.md), each loading here returns the entire symmetric strain tensor under a known unit uniaxial stress. This is an idealized full-field characterization scenario; it assumes the measured strain has already been reduced to the effective tensor with the proper specimen and loading conditions. Noise bounds refer to a common Kelvin norm and are not instrument specs.

In 3D, six such load orientations are necessary to force a vanishing all-direction auxetic tolerance, **even for deterministic adaptation and exact noiseless full-strain data**. Six independent projectors suffice to determine the compliance. Among fixed designs with six loads the six icosahedral axes minimize the worst linear reconstruction amplification: in Kelvin Frobenius norms it is exactly sqrt(5)/2 times the stacked Euclidean error of the six strain tensors. The result concerns stress-axis conditioning, not the smaller number of physical experiments needed to impose several loads in one apparatus.

## Why fewer exact full-strain loads cannot certify the behavior

For general dimension d let m=d(d+1)/2. Let S₀ be isotropic with hydrostatic compliance eigenvalue one and trace-free eigenvalue t>0 small. All its r=1+ν are d t/[1+(d−1)t] and can be made arbitrarily small. Run any deterministic strategy with at most m−1 uniaxial full-strain reads on this actual tensor. Let N_i=n_i n_iᵀ be its chosen stresses. Choose a unit Frobenius symmetric Q orthogonal to all the N_i. The positive definite tensor S₁=S₀+Q⊗Q gives exactly the same strains S₁ N_i=S₀ N_i, so the same adaptive decisions as well. With at least one test, write Q=a e₀+Q_dev; orthogonality gives |a|/sqrt(d)≤||Q_dev|| sqrt(1−1/d), hence ||Q_dev||≥1/sqrt(d). With no tests simply choose Q trace-free.

Pick perpendicular eigendirections n,m of Q_dev, with the largest absolute eigenvalue and one of opposite sign. Their difference D=N−M satisfies |Q:D|≥1/d. The numerators of r for the two opposite ordered tests sum to S₁(D,D)≥1/d²; one is at least 1/(2d²). Its denominator S₁(N,N) is at most two (take t≤1). Hence some unobserved directional error is at least 1/(4d²) uniformly, even though the baseline error tends to zero. The actual two tensors are fixed by the end of the transcript, and all earlier answers are exactly equal. No earlier choice was supplied erroneous stress or strain data. This argument does not require a noise oracle and is independent of conditioning of the chosen directions.

## Exact best fixed conditioning

Let P have the vectorized unit-norm projectors N_i as its columns in Kelvin coordinates, and F=PPᵀ. For square independent P the readout relation is E=S P. Stacked Frobenius noise Ξ yields the linear estimate (E+Ξ)P⁻¹, exact at zero noise, optionally projected to symmetric tensors to reduce the norm of its error; the error amplification bound is 1/sqrt(λ_min(F)). This accuracy is optimal locally even restricting to symmetric SPD tensors: taking the perturbation Q⊗Q for a unit least-eigenvalue eigenvector Q of F gives unit tensor Frobenius norm and stacked data norm sqrt(λ_min(F)). Two nearby positive definite tensors along this perturbation with a midpoint observation establish the same deterministic lower bound for any estimator in a neighborhood of an interior SPD tensor.

To bound an arbitrary design, restrict the frame trace to the trace-free subspace of dimension q=m−1. Each unit rank-one projector has squared trace-free length 1−1/d. Hence λ_min(F)≤m(1−1/d)/q, which is 4/5 for d=3,m=6. Put φ=(1+sqrt(5))/2 and take the normalized axes

    (0,1,±φ),  (1,±φ,0),  (φ,0,±1).

Every distinct pair has squared direction inner product 1/5. The Gram matrix of their stress projectors is therefore (4/5)I+(1/5)11ᵀ, with eigenvalues 4/5 (fivefold) and 2 (hydrostatic). They attain the frame bound, so 1/sqrt(λ_min)=sqrt(5)/2 is optimal with exactly six fixed uniaxial stresses. This claim uses full-tensor strain readout, not just an axial or a Poisson scalar at each axis.

Under the same construction in 2D the three physical axes 0°,60°,120° give Gram diagonal one and off-diagonal 1/4, achieving λ_min=3/4 and amplification 2/sqrt(3). Their agreement with the optimal scalar trine is a planar coincidence; the earlier six-cycle has a different purpose and direction set.

## Use and limits

Full compliance recovery requires dimensionful, calibrated strain components, known actual stress directions, and effective uniaxial stress rather than constrained displacement. Scalar-readout or effective-boundary models require different conditioning. This result supplies an exact design in a mathematical norm, not likely errors for a particular camera, elastic fixture, microstructured specimen, or three-dimensional constitutive inversion from surface-only data.

Run python3 check.py and compare replay.txt; exact arithmetic in Q(sqrt(5)) verifies the projective Gram, and rational checks give the frame limits and unseen-error constant. The icosahedron geometry itself is classical.
