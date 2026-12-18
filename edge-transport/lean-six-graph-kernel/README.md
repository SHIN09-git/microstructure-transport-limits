# Pure-kernel 12³ primal/dual transport witnesses

This proof pins the real finite graph and two loadings `(1,1,1)` and
`(1,-1,0)` of the [sparse-wire example](https://github.com/SHIN09-git/microstructure-transport-limits/blob/66374ea2857d076de71fbcd9ff3eb86fd8852815/edge-transport/exact-six-distance-fields/sparse-wire-example.md).
It uses the same x-major vertex enumeration, three outgoing positive-coordinate
edges per vertex (with modulo-12 seams), phase label function, and Q=10⁹.
`Packed.lean` stores the exact already constructed 5,184 oriented flows and
1,728 vertex potentials for each load, in a balanced lookup of 16 signed
48-bit lanes per packed integer. An untrusted witness generator may use
floating point. No floating-point proof, native decision, compiler trust,
or assumed data-integrity axiom enters Lean.

- `Blocks.lean` checks all 96 blocks of 36 rows (48 blocks per direction).
  Each block checks the actual Kirchhoff equations, A flux support on
  high/high edges only, B zero affine gradient on high/high edges, and the
  exact signed integer A dual and B upper-primal energy sums. A verified
  append lemma and explicit enumeration equality concatenate all rows. The
  strict margins are normalized by 1728 times the squared loading norm
  (3 or 2) and Q².
- `Topology.lean` proves the forward and backward modular neighbors
  are inverse on all period vertices, and that the checked row equals
  the incoming-minus-outgoing divergence of the actual oriented edge list.
  `Bridge.lean` uses the reusable summation-by-parts and graph weak duality
  proof in `GraphDuality.lean` for A, and proves the B comparison using
  the actual zero-drop equations plus the edge upper weights.
- `Harmonic.lean` encodes the conductance and its inverse by a common
  positive integer denominator C=2R(R+1) for low conductivity s=1/R.
  The diagonal (“same label”) weights are 1 and 1/R; mixed edges carry
  2/(R+1). The mixed B upper weight is 2/R as in the original proof.
- `EndToEnd.lean` states the concrete inequalities for both loads, between
  every A trial potential on the fixed Q-scaled integer grid and the
  supplied B trial potential: factor 12 at s=1/200000 with common
  background 1/100000, and factor 60 at s=1/1000000 with zero background.
  The displayed cross-multiplications are exact. The positivity gap supplied
  by the certificate margins is stronger than a strict comparison of two
  computed minimizers: no minimizer is assumed or used.

Not machine-checked here: minimizing over real-valued potentials rather than
the stated integer scaling, reducing arbitrary directions to the two named
loads by cyclic tensor symmetry, lifting the finite graph to the continuum,
curved/Borel cuts, or any measured physical conductivity. The finite graph
functional inequalities are not a PDE certificate.

## Replay

With Lean 4.24.0 on PATH, no external Lake dependencies:

    sha256sum -c SHA256SUMS
    lake build
    lake env lean EndToEnd.lean

The largest build job checks the 96 blocks in the kernel; allow a few minutes.
The sources print their theorem dependencies. Both data verification and
case-study integration use the ordinary kernel, not `native_decide`.
For an optional exact provenance replay against the pinned public checker:

    git show 66374ea2857d076de71fbcd9ff3eb86fd8852815:edge-transport/exact-six-distance-fields/check.py > original-check.py
    python3 -B replay_witness.py original-check.py

The Python verifier fails closed on other checker bytes, changes only the
original function's return values to expose its existing rounded arrays, and
compares every resulting integer in order. The exact witness floors are
proved by Lean even without this Python step.
