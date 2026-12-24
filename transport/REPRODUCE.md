# Reproducing the results

[Overview](../README.md) · [Theory](THEORY.md) · [Research map](EVIDENCE.md)

## 1. Quick check with no dependencies

From the root of this repository, use Python 3.10+ with assertions enabled. Do not use `-O` or set `PYTHONOPTIMIZE`.

```sh
python -B transport/check.py
```

The [script](check.py) independently implements the nominal M3 geometry at side 256 using signed-permutation orbits. It checks phase volumes, the 24 changes and seam locations, deletion/addition counts, the exact six- and eight-point witnesses, the two main energy bounds and arithmetic for the two probe budgets. It uses rational comparisons for the inequalities. Expect:

```text
M3: 24 of 16,777,216 labels differ; high fraction 1/2 in each
Common edits: D6 = 9/1048576, D8 = 3/262144 (0.00114441%)
```

Subsequent lines report ratios >54.83 and >38.48, then separations >11.33 and >26.15. The quick check takes the trial-field formulas and patch constants as inputs. It does not verify topology or every queried support. To regenerate the [section chart](sections.svg) in a POSIX shell:

```sh
python -B transport/check.py --svg > sections.rebuilt.svg
cmp transport/sections.svg sections.rebuilt.svg
```

No filtering, interpolation or conductivity simulation is used. Each row fixes $z=64$ or $8$; columns have $x=117,\ldots,139$, and rows have $y=z+4,\ldots,z-4$. Outlines are at $x=128$.

## 2. Full finite checks, offline after dependencies

Use Python 3.10+ with NumPy and SciPy, preferably in a fresh virtual environment. One setup example is `python -m pip install numpy scipy`. The checkers build full 3D arrays, so run sequentially. No private files or credentials are required. From this repository's root:

```sh
python -B evidence/combined-cubic/verify.py
python -B evidence/combined-cubic/tolerance.py
python -B evidence/registered-probes/registered_probe.py --repo evidence
python -B evidence/probe-certificates/calibrate.py
python -B evidence/probe-certificates/query_law.py
python -B evidence/finite-transport-paper/verify_cubic.py
python -B evidence/finite-transport-paper/audit_planar.py --baseline evidence/planar-baseline
```

| Check | What to inspect |
|:--|:--|
| [Nominal M3](../evidence/combined-cubic/README.md) | 128³ and 256³ hashes, exact tuple witnesses, connectedness, disjoint windings, stored integer flows and cuts. Low-phase cut values 4,287 and 17,455. |
| [M3 tolerance](../evidence/combined-cubic/tolerance.md) | Rebuilt editable sets, extreme graphs, different flow certificates and offsets avoiding every editable site. At 256³ the all-on edit changes 24,288 positions in each cell. |
| [Registered supplement](../evidence/registered-probes/README.md) | Counted callbacks, both shape extremes, simultaneous edits, negative controls and the older detector's abstentions. See [reference transcript](../evidence/registered-probes/replay.txt). |
| [Earlier calibration](../evidence/probe-certificates/probes.md) | Twelve unperturbed fixtures and tests of misregistration, missing and incorrect labels. The old detector can be fooled by unflagged errors. |
| [Query family](../evidence/probe-certificates/query-law.md) | Exact arithmetic and finite instances. The all-size randomized lower bound is a separate decision-tree argument. |
| [Independent cubic check](../evidence/finite-transport-paper/realizable-midpoints.md) | Full-array reimplementation for M1/M2, including the cubic midpoint for M2. See [cubic transcript](../evidence/finite-transport-paper/cubic-checks.txt). |
| [Planar audit](../evidence/finite-transport-paper/verification.md) | Rebuilt planar geometry and exact re-integration of trial fields, using the original 25 inputs. Compare [planar transcript](../evidence/finite-transport-paper/planar-checks.txt); rounded trial vectors can vary across solvers. |

The first three commands require only NumPy in addition to the standard library. To search afresh for the 3D flow witnesses, add `--regenerate` to either of the first two commands with SciPy installed. Regenerated flows need not be identical; capacity, conservation and cut totals must still pass.

**Two snapshots are intentional.** The main evidence is from [3a046fa9](https://github.com/SHIN09-git/square-lattice-seven-site-bound/tree/3a046fa9c25015c304639a0dca0393ad9658b623/). The planar audit checks [25 Git blob IDs](../evidence/finite-transport-paper/BASELINE.txt) from [d3fc23a1](https://github.com/SHIN09-git/square-lattice-seven-site-bound/tree/d3fc23a1a4ec35376b53b27ec2e6d90f0307b1bd), preserved in `evidence/planar-baseline`. Later text clarifies that a row count in `fabrication-tolerance/iid.md` concerns the central row of a strip. Running the pinned audit against the later tree would fail the hash check. Do not bypass it or change line endings.

## 3. Reproduce from the original sources instead

For all original scripts, theory notes, large window witnesses and historical context, fetch the published research branch and check out the exact revisions. In a POSIX shell from an empty working directory:

```sh
git clone --single-branch --branch research/conductivity-frontiers-20261216 \
  https://github.com/SHIN09-git/square-lattice-seven-site-bound.git source
git -C source checkout --detach 3a046fa9c25015c304639a0dca0393ad9658b623
git -C source worktree add --detach ../baseline d3fc23a1a4ec35376b53b27ec2e6d90f0307b1bd
python -B source/combined-cubic/verify.py
python -B source/combined-cubic/tolerance.py
python -B source/registered-probes/registered_probe.py --repo source
python -B source/finite-transport-paper/audit_planar.py --baseline baseline
```

Use a byte-preserving checkout for the baseline. In the other commands above, replace `evidence/` with `source/`. For earlier studies follow the [source index](https://github.com/SHIN09-git/square-lattice-seven-site-bound/blob/3a046fa9c25015c304639a0dca0393ad9658b623/conductivity-frontiers.md) and the individual instructions in the [research map](EVIDENCE.md). The compact snapshot here is not a replacement for every historical branch.

### Historical five-point and contrast-reversal replays

The [five-point](../evidence/five-deck-conductivity/README.md) and [contrast-reversal](../evidence/contrast-reversal/README.md) notes are preserved evidence, not self-contained source trees. Their local command blocks assume sibling modules absent from this compact mirror. In particular, `enclose.py` needs the original finite-conductivity implementation; the contrast-reversal energy replay uses helpers in the original source tree. Do not install similarly named packages to satisfy these imports.

Use the **source** checkout created and detached at `3a046fa9c25015c304639a0dca0393ad9658b623` above. Start beside the `source` directory:

```sh
(cd source/five-deck-conductivity && python -B samples.py)
(cd source/five-deck-conductivity && python -B enclose.py)
(cd source/five-deck-conductivity && python -B enclose.py --coarse)
(cd source/contrast-reversal && python -B compact.py)
(cd source/contrast-reversal && python -B sign_proof.py)
(cd source/contrast-reversal && python -B energies.py)
```

See the fixed upstream instructions for [five-point conductivity](https://github.com/SHIN09-git/square-lattice-seven-site-bound/blob/3a046fa9c25015c304639a0dca0393ad9658b623/five-deck-conductivity/README.md#5-运行) and [contrast reversal](https://github.com/SHIN09-git/square-lattice-seven-site-bound/blob/3a046fa9c25015c304639a0dca0393ad9658b623/contrast-reversal/README.md#5-复算). Use Python 3.10+ with assertions enabled. The finite pattern/proof checks use only the standard library; the energy replays also require NumPy, SciPy and threadpoolctl. The evidence files and their hashes in this mirror are unchanged. These commands are separate from the M3 replay in Section 2.

## 4. What still needs review

A reproducible certificate distinguishes integer counts, admissible fields and physical claims. Code can check the finite arrays and rational arithmetic; a reader must still check the half-strip lifting argument, voltage traces, weak divergence at the tube corners and creases, and which perturbations the supports avoid. The independent M1/M2 and planar audit is not external review of M3. No physical specimen was measured.
