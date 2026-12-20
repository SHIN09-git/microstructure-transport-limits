# Rotated tensor thermal memory: exact directional cutoff by a Schur complement

Author-checked research note; not peer reviewed. Generalizes the [normal–tangential theorem](../anisotropic-thermal-memory-cutoff/README.md) to off-diagonal tensor coefficients and frequency-dependent principal directions.

Let K(s)=K∞+∫(s+r)^{-1}dM(r) be a real symmetric conductivity tensor with positive-semidefinite constant K∞ and matrix-valued nonnegative spectrum M, integrable after the weight (1+r)^{-1}. Assume K(s) is positive definite on s>0. For a fixed unit lateral direction e and normal n, write A=eᵀKe, B=eᵀKn, c=nᵀKn and h=A−B²/c. The collocated inward heat flux to surface temperature impedance at tangential squared wavenumber q is

    Z_q(s) = [c(s)(Cs+q h(s))]^{−1/2}.

Its Stieltjes cutoff is

    q* = sup_(0<x<r*) Cx/h(−x),

where r* is the smallest rate in the support of the trace of M restricted to span(e,n), taken ∞ if the compressed spectrum is zero. The cutoff is 0 for r*=0 and ∞ for a constant compressed tensor. For a fixed direction this is the exact boundary; it need not be obtained by ignoring B or using an eigenvalue of K at one frequency.

### Halfspace reduction and positive spectrum

Set the tangential Fourier vector to sqrt(q)e and let b=sqrt(q)B. The decaying mode exp(−λz) solves c λ²−2ib λ−(q A+Cs)=0, with root (ib+sqrt(c(qA+Cs)−b²))/c for real positive s. Its inward flux at the boundary is (c λ−ib) times its temperature. This gives the displayed transfer on s>0, sufficient for a Stieltjes classification by analytic continuation.

The scalar c is Stieltjes and zero-free on the slit plane because it is a positive constant or has negative imaginary part in the upper half-plane and conjugate symmetry. The vector w=e−(B/c)n obeys nᵀKw=0 and w*Kw=h (conjugation on the first factor only). Hence Im h=w*Im(K)w≤0 in the upper half-plane, while h is holomorphic in the slit plane and positive on s>0. The scalar Stieltjes characterization applies. Let r_c,r_h be the respective support edges of c,h. Both multipliers continue in the real gap below r*, with c>0, so r_c,r_h≥r*. If r_c=r*, their minimum is r*. If r_c>r*, the cross measure has no mass below r_c because M(E) is positive semidefinite and any vanishing n diagonal of M(E) implies vanishing cross entry. Therefore B²/c is analytic and real across all real rates below r_c, and cannot change the singular Stieltjes measure of A there by inversion. The tangential spectrum, which supplies the trace support at r*, thus persists in h. This also covers atoms at zero. It follows that min(r_c,r_h)=r*. Applying the preceding anisotropic scalar result completes the proof.

### Exact example with off-diagonal memory

For C=1 take (in order e,n)

    K(s) = [[3,1],[1,2]] + [[1,1],[1,1]]/(s+1).

Here the combined edge is 1 and h=5/2+1/[4(s+3/2)]. The derivative of x/h(−x) on (0,1) is positive: the numerator h(−x)−x d h(−x)/dx decreases and is still 2 at x=1. Thus q*=1/3. Ignoring the off-diagonal entry would use A=3+1/(s+1), giving q*≤1/4. The memory and constant tensors in this example do not commute, so one frequency-independent rotation need not diagonalize K. These are planar mode calculations, not inferences from a finite-beam experiment.

Replay: python3 check.py | cmp - replay.txt; the checker uses exact rational identities for the example. For the scalar Stieltjes characterization see [Schilling, Song and Vondraček](https://doi.org/10.1515/9783110269338).
