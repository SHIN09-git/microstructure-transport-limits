# Exact six-point lattice word counts

Pinned public source: SHIN09-git/microstructure-transport-limits,
66374ea2857d076de71fbcd9ff3eb86fd8852815,
edge-transport/exact-six-distance-fields/sparse-wire-example.md.

Build using Lean 4.24.0 (commit 797c613eb9b6d4ec95db23e3e00af9ac6657f24b):
```sh
lake build
lake env lean Words.lean
```
There are no external Lake dependencies; only Lean Std.
`build.txt` records the version, compilation and axiom audit.

- `equal_volume`: exact 864/864 positive/negative lattice counts.
- `seventh_difference`: exact high-only witness has 26 versus 25
  translates, so the normalized difference is 1/1728.
- `concrete_odd_coset`: for each residue representative and every
  arbitrary list of one, three, or five actual offsets, the signed
  product sum on the 64 coset translates is zero. The proof is a
  literal label-table involution, not a Fourier numerical check.
- `exact_word_counts_through_six`: all fixed binary patterns for up
  to six arbitrary offsets, with repeats allowed, have identical
  integer counts on the 27×64 coset enumeration under sign reversal.
  This enumeration is the 12³ lattice in radix-3 coordinates:
  each coordinate has its unique canonical form y+3u for
  0≤y<3, 0≤u<4. Counts are proved one coset at a time by subword
  expansion and exact odd-product cancellation.

Finite counts and the witness use kernel reduction (`decide`);
none of the project uses `native_decide` or custom axioms.
The universal theorem uses only ordinary Lean foundation axioms as
printed in the transcript. No graph energy, continuum-distance
geometry, Borel cuts, coating, adaptive measurement, or homogenized
conductivity/PDE theorem is formalized by this package.
