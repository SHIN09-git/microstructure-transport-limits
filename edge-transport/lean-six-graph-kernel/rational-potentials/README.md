# Rational periodic trial potentials for the same exact 12³ graph

This package is independent of any absolute workspace path. Its sole dependency
is the immediately enclosing, unchanged Lean 4.24.0 package, published at
`e9906f1de4026df1b0d540365aff9749780b42ee`. It reuses its original graph,
two affine loads (1,1,1) and (1,-1,0), and all its already kernel-checked
flow and potential data. There is no new witness search.

For any Lean rational potential on the graph, take W to be the product
of the positive reduced denominators on the 1728 quotient vertices.
Lean proves that the rescaled integral potential represents exactly
those same rationals at denominator WQ, where Q=10⁹ was the original scale.
Multiplying the old affine loads and currents by W preserves vertex
conservation and multiplies the integer dual energy by W². The old
B trial potential is also scaled by W, without changing its physical value,
and its upper bound scales by W².

`RatSemantics.lean` proves that the cleared numerators evaluate exactly
the ordinary rational graph energy, and states four actual inequalities
of rational energies, for all rational A test potentials versus the
original fixed B witness:

- both loads: >12 at low phase 1/200000 and common normalized background
  1/100000;
- both loads: >60 at low phase 1/1000000 and zero background.

The literal background added to each unnormalized graph functional in
the 12-fold statements is 1728 times the squared loading norm times
1/100000. The normalization factor without background is likewise
1728 times squared loading norm; their values are 5184 and 3456 for the
axial and transverse loads. No periodic real-potential variational
minimum, cyclic all-direction tensor extension, continuum transport,
Borel area cuts, or measurement result is formalized.

## Replay

Use Lean 4.24.0. From this directory:

    sha256sum -c SHA256SUMS
    lake build
    lake env lean RatSemantics.lean

A totally fresh checkout may take a few minutes to rebuild the original 96
witness blocks. If the parent package has already been built, the new proofs
are small. No new external dependencies, `native_decide`, custom axioms,
or proof placeholders are used. The theorem dependency printouts use only
the standard Lean axioms.
