# Five mixed-stress loads can certify 3D auxetic behavior, but lose a square root

Author-checked effective elasticity result, not independently reviewed or measured. Unlike the [uniaxial full-strain readout result](https://github.com/SHIN09-git/microstructure-transport-limits/blob/3101a56aa7e9d4d088087ef8624030437f7158be/auxetic-full-strain-icosahedral/README.md), a query here can apply any prescribed symmetric stress tensor and read the entire strain tensor. This is an idealized effective constitutive experiment; mixed tensile and compressive stresses may be difficult to create in a single fixture. No microstructure or three-dimensional full-tensor access is inferred from a surface image.

In d≥2 set q=d(d+1)/2−1 and normalize the reference nearly dilational compliance to

    S_ε = e₀⊗e₀ + ε I_dev,      e₀=I/sqrt(d),       ε>0 small.

Its uniformly directional r=1+ν is of order ε. Consider the uncertainty after exact strain data coincide with this reference at the selected test stresses. With fewer than q mixed-stress loads, one cannot force this all-direction uncertainty to shrink at all. With q loads there is an explicit design giving a worst compatible |r|=O(sqrt ε), and **every** deterministic design (including adaptive ones along the reference transcript) admits a compatible tensor with |r|≥c_d sqrt ε. With q+1 independent loads the compliance is identified exactly. Thus d=3 can trade one load (five rather than six) for a square-root loss, but this statement is conditional on the stated reference calibration, not an all-specimen accuracy guarantee.

## Upper: leave a deliberately tilted invisible direction

Choose a unit trace-free symmetric tensor T. Take any q independent applied stress tensors spanning the hyperplane perpendicular to Q=e₀+sqrt(ε) T. An explicit choice is the q−1 deviatoric directions perpendicular to T plus the single mixed stress T−sqrt(ε)e₀. Every symmetric compliant tensor agreeing with the reference on these stresses must have

    S = S_ε + λ Q⊗Q

for some real λ, since its difference vanishes on a hyperplane. Positive definiteness implies λ>−1/2: Q:S_ε^(-1):Q=2. For a unit uniaxial projector N and orthogonal M, put D=N−M. Then |Q:D|≤sqrt(2ε) and Q:N=1/sqrt(d)+O(sqrt ε), strictly bounded away from zero. Baseline numerator S_ε(N,D)=ε and denominator S_ε(N,N)=1/d+O(ε).

For λ≥0, the ratio of the rank-one numerator to its own denominator is (Q:D)/(Q:N)=O(sqrt ε) and the two positive denominator contributions imply the combined bound. For −1/2<λ<0 the full denominator is at least 1/d−(1/2)(1/sqrt(d)+sqrt ε)², bounded positively for small ε, and its numerator is O(sqrt ε). Hence the whole compatible class has the claimed tolerance.

The same upper order survives absolute errors ≤c_d ε on the entire response operator restricted to those q stress directions, in normalized effective units, for sufficiently small fixed c_d. By symmetry write the difference as λ Q⊗Q plus a matrix E with norm O(c_d ε) (remove the Q–Q entry and bound the W and cross blocks from the restriction). Testing positivity on S_ε^(-1)Q gives λ>−1/2−O(c_d), since its norm squared is 1+1/ε; the two preceding denominator and numerator bounds remain valid. A noise estimate for a sample or apparatus is separate from this mathematical perturbation model.

## Lower: arbitrary mixed directions, exact reference outputs

Run the deterministic strategy on S_ε and keep its exact transcript. If the stress span has codimension at least two, its orthogonal complement contains a unit trace-free Q. For large λ>0, S_ε+λ Q⊗Q has the same responses and an unknown-direction |r| bounded positively below: choose n,m eigendirections of Q with maximally different eigenvalues, and take n with maximum absolute eigenvalue. The limiting ratio is (Q:N−Q:M)/(Q:N), which does not vanish. If the load span has codimension exactly one, normalize its invisible Q as a e₀+t T with a≥0, a²+t²=1, T unit trace-free when t>0.

If t≥sqrt ε, choose λ positive large. Among the extreme eigenvectors of Q choose n with maximum absolute eigenvalue and the opposite extreme for m. The eigenvalue spread is t times that of T, which is at least t/sqrt d. As |Q:N|≤1, the same limiting ratio has magnitude at least t/sqrt d≥sqrt(ε/d). A finite λ suffices to retain a fixed fraction of this bound.

If t≤sqrt ε, let λ approach the negative SPD boundary −1/V from above, with V=Q:S_ε^(-1):Q=a²+t²/ε≤2. For ε sufficiently small each Q:N=a/sqrt(d)+t T:N is bounded below by a positive dimensional constant. If t>0 choose orthogonal eigenvectors of T with eigenvalue gap at least 1/sqrt d and select the *order* of the pair so that the correction to the numerator is positive. The selected numerator at the boundary is at least c_d(ε+t), while the denominator is at most

    C_d [ε + t + t²/ε].

Indeed the hydrostatic entry at the boundary is 1−a²/V=t²/(εV), the coupling has size at most C_d t, and the deviatoric block is PSD with norm at most ε. The same estimates hold for t=0 with numerator ε. The ratio is ≥c_d sqrt ε, since t≤sqrt ε. A nonzero numerator ensures the denominator of the positive semidefinite limiting form is nonzero by its Cauchy–Schwarz inequality. Choose λ strictly inside so the lower bound persists for an SPD tensor. In each case all tested strains are unchanged because the whole perturbation vanishes on their stress span; hence adaptation cannot distinguish it along the reference transcript.

This identifies an information tradeoff specific to knowing full strain under possibly mixed stress, not a claim about what a single-camera uniaxial test can infer. Run python3 check.py and compare replay.txt; it verifies the exact rank-one positivity threshold and representative scaling inequalities.
