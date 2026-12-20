# A degenerate local viscoelastic amplitude can acquire extra mass at its own rate

Author-checked research note; not peer reviewed. This fills the semidefinite case left open in the [multiple-rate theorem](../multiple-viscoelastic-rates-intrinsic-residues/README.md). Quasistatic homogenization and the same positive local amplitudes M_j are assumed.

At any distinct intrinsic rate r_j, the effective spectral atom is **at least** H(M_j) as a quadratic form, even when M_j vanishes on part of the cell. At the largest r_j equality still holds with no coercivity assumption. At a smaller r_j equality can fail: an independently generated geometric mode can coincide with the prescribed rate and add effective mass there. Consequently a measured spectral atom at a known constituent rate does not always quantify that constituent's retained relaxation alone.

### Forced intrinsic subspaces

Use the previous notation B_j=M_j^{1/2}, internal-field rates R, compatibility inclusion i, J=B i (i* C_I i)^{-1} i* B*, effective rate operator L=R^{1/2}(I−J)R^{1/2}, and loading vector h=R^{1/2} B u_I. Define K_j to consist of internal fields supported only in block j and orthogonal in that block to the closure of B_j V, where V is the compatibility fluctuation space. Then J vanishes on K_j and R^{1/2} acts as sqrt(r_j), so K_j is a subspace of the eigenspace of L at r_j. The mass forced by this part is

    ||Proj_(K_j) h||²/r_j
       = dist(B_j E, closure(B_j V))²
       = E:H(M_j):E,

because the instantaneous strain u_I differs from E by a compatible fluctuation. The remaining mass at the same rate is the squared projection onto the eigenspace complement of K_j, divided by r_j; it is nonnegative. This decomposition is well-defined even if the static M_j infimum is not attained.

If r_j is largest and Ly=r_j y, then r_jI≥R≥L implies both (r_jI−R)y=0 and (R−L)y=0 by positivity. Thus y lies only in the r_j block and J kills it there; the kernel of J is exactly the orthogonal complement of B V. Hence that full eigenspace equals K_j. This equality does not assert an isolation gap when amplitudes become arbitrarily small. For coercive M_j at any distinct rate, the previous analyticity theorem independently gives equality and an isolation interval.

### Exact scalar three-layer counterexample at a smaller rate

Take all C₀=1. Half the cell has local modulus 1+s/(s+1). The remaining two quarter layers have local moduli 1+(1/2)s/(s+2) and 1+(3/2)s/(s+2). Load normal to the layers, so the effective modulus is the harmonic mean. The normalized harmonic mean of the two quarter-layer types has an internally generated pole at s=−1 with residue −1/8, while the first layer has its intrinsic residue −1 there. Combining the half blocks in series gives total residue −2/9 at s=−1. Thus the effective mass at rate 1 is 2/9 even though H(M₁)=0, since the local rate-1 amplitude is zero on both quarter layers and its static harmonic mean vanishes. The rate-2 local amplitude is also absent from the first half; consistent with the largest-rate theorem, the rate-2 atom is absent. This is exact for a simple three-layer period by associativity of the scalar series harmonic mean, not a finite-scale hierarchical approximation.

Replay: python3 check.py | cmp - replay.txt. No claim is made that a real composite exhibits accidental exact rate coincidence.
