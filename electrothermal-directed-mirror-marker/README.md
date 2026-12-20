# A directional thermal channel reveals mirror geometry only dynamically

Author self-check; mathematical passive directed-ring model, not a demonstration of real thermal nonreciprocity or an experimental protocol. This follows the [reflection-invariant thermal harmonics](../electrothermal-binary-ninth-split/README.md). Unlike that model, a prescribed stationary directed heat-transport term is present. A skew generator is **assumed**, not claimed obtainable simply by modulating a reciprocal conductivity in time (compare [reciprocity cautions](https://doi.org/10.1038/s41467-021-27903-3)). This is a distinction between measurement information and an engineering scheme to manufacture a directional boundary.

Let the cyclic shift be S, reflection P with PSP=S^T, and thermal matrix A=(h+2κ)I−(κ+v)S−(κ−v)S^T, h,κ,C>0 and |v|<κ. Thus the real generator has positive diffusion+drift rates, a uniform sink, and P A P=A^T. The current path is series and prescribed; voltage is I r^T(1+αθ), local temperature law exactly linear with common α, source I² diag(r)(1+αθ). Compare any positive profile r with its mirror P r in the same, **unreversed** directional thermal medium.

**Three exact facts.**

1. Linear resistance and complete electrical third harmonic are always mirror blind: for G_z=(A+z C I)^(-1), reflection sends G_z to G_z^T, while r^T G_z r is invariant under transpose. This remains true with arbitrary v in the stated model.
2. The entire steady current–voltage curve in the regime of existence, not merely its weak expansion, is mirror blind. For fixed current I the steady temperature solves (A−α I² diag r)θ=I² r and
   V=I∑r+α I³ r^T(A−α I² diag r)^(-1)r.
   The mirrored expression has the transpose matrix with diag r fixed after reflection, so the scalar is unchanged. Sufficiently small currents are in the well-posed regime. This claim is for linear local temperature sensitivity, not arbitrary nonlinear thermometry.
3. At nonzero frequency the fifth coefficient is sensitive in a simple binary witness. Let G_j=G_(js). From the perturbation recurrence,
   V5(r)−V5(P r)=α² r^T [G4 diag(r)G2−G2 diag(r)G4] r.
   Distinct thermal time resolvents do not generally commute through the resistance multiplication. At zero frequency they are equal, recovering the dc invariance.

## Explicit all-nonzero-frequency witness

Take six sites, r=1+χ_{0,1,3}, same high-site value two, with h=κ=C=α=1 and v=1/2. S is defined by (S u)_j=u_(j+1). The mirror is not a translate (the gap sequence has distinct values and is reversed). Clearing the two known resolvent denominators gives the exact coefficient contrast

    ΔV5(s) = 8s (13312 s^4+69120 s^3+128688 s²+102384 s+30133) / D(s),
    D=(2s+5)(4s+5)
       (16s²+32s+19)(16s²+64s+67)
       (64s²+64s+19)(64s²+128s+67).

The denominator is nonzero on the physical imaginary axis by thermal dissipativity (also immediate from its factors). At s=iω, ω>0, the quartic's imaginary part vanishes only when ω²=237/160; its real part there is −6563911/50≠0, so the witness separates at **every** positive frequency. At small s the contrast is first order in s, so exact discrimination need not imply a large small-frequency signal. The two profiles remain indistinguishable from the complete stationary current sweep and complete third harmonic.

The derivation is rational and checkable without trusting symbolic simplification: the original resolvent expression has numerator degree ≤10 over both degree-six determinant factors. Each determinant has factors (x−2)(x+2)((x−1)²+3v²)((x+1)²+3v²), the eigenvalues of the circulant with x=3+2s or 3+4s. The displayed reduced denominator removes (x−2) for each; both sides can be compared exactly at eleven distinct nonnegative rational s, fixing the degree-10 common numerator. The model's unknown κ/h, phase calibration, contact heating and high-harmonic noise were not validated; this is not a construction recipe.

Run `python3 check.py | cmp - replay.txt`.
