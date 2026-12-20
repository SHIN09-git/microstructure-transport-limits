# One-channel phase-field data: a true mobility ambiguity in four-component mixtures

Research draft, author checked; no independent review or experiment.

The [ternary one-channel reconstruction](https://github.com/SHIN09-git/microstructure-transport-limits/tree/2b9f5f3636eb9e99fbd74a262afd2f50dfaf2d2c/spinodal-one-channel-ternary) applies to two independent concentrations. A moving blind eigenvector at each wavelength by itself does **not** prove that joint observations across wavelengths are insufficient. We give that stronger nonidentifiability in three independent concentrations when mobility is unknown, an exact recovery criterion with a known mobility, and a separate four-independent-concentration failure even with fixed known mobility. These are linear response results; nonlinear constitutive probes or additional observed species may remove the ambiguity.

## Observable pencil and physical constraints

At a uniform composition the linear response generator is −s(B+sA), with s=|k|²>0, A=MK with positive stiffness K, B=MH with symmetric bulk Hessian H, and positive symmetric Onsager mobility M. An experiment can prepare every input perturbation, but images only ℓ=e₁ᵀ. Thus its entire datum is ℓ exp[tL_s] as a row, for all t and s. Equivalently know row powers of the pencil A+z B at all positive z (z=1/s rescales time by a known constant). In the positive examples all coefficient fields are constant on a composition neighborhood, so H is an actual Hessian of a quadratic f, not an arbitrary unphysical matrix. Irreducibility always means no common nontrivial invariant subspace after the physical simultaneous symmetrization.

## Three independent concentrations: unknown mobility makes exact aliases

Take
```
A=3I+e₁e₂ᵀ+e₂e₁ᵀ,    B=4I+e₁e₃ᵀ+e₃e₁ᵀ,    M=I .
```
For 0<d<1 let G=I+d(e₁e₂ᵀ+e₂e₁ᵀ) and instead use
```
A'=A−d e₃e₃ᵀ,    B'=B+d e₂e₃ᵀ,    M'=G .
```
These are distinct physical triples. A'G is symmetric positive definite because G commutes with A' and both are SPD. B'G is symmetric positive definite (equivalently the whitened B' is symmetric with diagonal 4 and offdiagonal e₃ coupling G^(1/2)e₁ of norm 1). Thus K'=G⁻¹A' and H'=G⁻¹B' are symmetric SPD. Initial symmetrizer scale can be normalized if desired by multiplying the symmetrizer by an overall positive constant and correspondingly rescaling K',H', without removing the difference. Both pairs are irreducible: A' has simple eigendirections e₁±e₂ and e₃, and whitened B' couples the third to both first directions with nonzero coefficients. The same holds at d=0. In particular the [full matrix uniqueness conditions](https://github.com/SHIN09-git/microstructure-transport-limits/tree/d541b8041cc07bf3bc09049df094297fec4bed4e/spinodal-multicomponent-linear-inverse) do not guarantee a single-channel inverse.

For every z, v_z=(0,−z,1) is an eigenvector of A+zB orthogonal to ℓ. The pencil perturbation is exactly −d v_z e₃ᵀ. Therefore ℓ(A+zB)^r annihilates v_z for every r. By induction, every row ℓ(A'+zB')^r equals the baseline row, so all time-resolved scalar linear data for every wavelength and every input are identical. A different noncommuting bona fide thermodynamic Hessian and mobility cannot be distinguished. This is stronger than an isolated bad wavelength and applies even though the blind line rotates with z. It is not an eigenvalue-only or a missing-input counterexample.

## Positive criterion with a known common mobility

If M is known at that composition, transform both pencils to the same Euclidean self-adjoint coordinates, with the measured row corresponding to a known vector e. Let w_r(z)=(A+zB)^r e in the whitened coordinates, as determined by the signed row histories. Suppose the collective span of these vectors over all z>0 and 0≤r≤d−1 is the whole species space (where d now denotes its dimension). Then the pencil is unique. If a second symmetric pencil has ΔA,ΔB, equality of the row powers gives (ΔA+zΔB)w_r(z)=0 for all r,z. By symmetry compare the bilinear pairings between w_i(z) and w_j(t) with the pencil evaluated at z and t. Both vanish, so for z≠t
```
(z−t) <w_i(z), ΔB w_j(t)> = 0 .
```
Continuity and the spanning assumption give ΔB=0, then ΔA=0. In fact d+1 distinct wavelengths suffice for this criterion when full time histories are available: for fixed sampled t, the left-hand pairing after division by z−t is polynomial of degree at most i≤d−1 in z and vanishes at the d other sample values; then polynomial interpolation in t extends the identity. With ΔB=0 the same number of values extends ΔA annihilation. There is no need for a single wavelength to reveal all modes. No noise or uniform spacing claim is made by this exact criterion.

When d≤3 the collective span is automatic from irreducibility. It cannot have dimension one because that makes e a common eigenvector. If it has dimension two and is proper, then for a nonempty open range in z the independent e and (A+zB)e span it (otherwise e would always be an eigenvector). For each such z it is the full cyclic space, invariant under A+zB; subtract two values to make the same proper space invariant under A and B. This contradicts irreducibility. Thus the unknown mobility in the preceding three-dimensional counterexample is a substantive ingredient.

## Four independent concentrations: even known mobility can fail

Use M=I and symmetric A with diagonal (4,3,3,7) and off-diagonal edges 12 and 34 of weight +1. Let symmetric B have diagonal (5,4,4,b) with b in a positive neighborhood of 8, and edges 13 of weight +1 and 24 of weight −1. Both are SPD. The accessible space for the pencil A+zB at any z from e₁ is span{e₁,e₂+z e₃}; the combination's coupling to e₄ cancels exactly. Hence all e₁ row observations ignore b, although changing b changes the bulk free energy.

The pair is nevertheless irreducible. A has two real two-by-two blocks in coordinates (1,2) and (4,3), with distinct eigenvalues (7±sqrt5)/2 and 5±sqrt5, respectively. Their diagonalizing rotation angles are different modulo π/2 (tan of twice these angles has magnitudes 2 and 1/2). The cross-block of B is the 90° rotation matrix up to sign in these coordinate orders; in the two A eigenbases all its entries are nonzero. An invariant subspace of A, which has simple eigenvalues, must be spanned by a subset of its eigenvectors. The resulting complete bipartite coupling in B forbids any proper common subset. Hence irreducibility is not enough for collective span in dimension four. This does not classify lower budgets when additional species or independent forcing of chemical potential are allowed.

Run `python3 check.py | cmp - replay.txt` with SymPy for exact simultaneous reciprocity of the alternate mobility, the blind perturbation and the constant unobserved diagonal example. No interpretation as a particular multicomponent alloy, raw optical acquisition, or a journal tier is asserted.
