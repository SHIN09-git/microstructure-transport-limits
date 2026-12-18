# Registered directional conductivity under one erroneous read event

Inputs: binary specimen at a correctly registered 256³ periodic grid, contrast
10⁶, x direction, and at most one adversarial wrong binary response across all
read events on each specimen. A repeated response is a distinct event. The
fixed trial fields and geometric perturbation class come from pinned
square-lattice-seven-site-bound commit 3a046fa9c25015c304639a0dca0393ad9658b623,
registered-probes. No external read or experiment is needed for this replay.

The initial seam responses must be within Hamming distance one of exactly one
of the two expected seam strings; uniqueness follows from their distance eight.
A classification alone is not an energy assertion. On an accepted transcript
the following arguments certify every specimen completion compatible with both
the transcript and the one-error budget.

A: each of four disjoint outer width-20 tubes retains the published x-flow;
the central tube is not credited. Each tube support is read once, except the
sole allowed contrary response is checked by two extra events and majority.
A real confirmed low rejects. After acceptance any hidden low must have consumed
the only wrong event on an initially high response; one coordinate cannot
affect distinct tubes. Three unaffected divergence-free trials therefore give
k_x ≥ 3/(256 R20) = 180/61504. The accepted geometry need not be a template.
On a promised A specimen at most one contrary report is cured by majority.

B: reuse the same continuous trial voltage. At the 72×201 collar and eligible
cells in the seven-layer D ∪ ring band, validate exact-low constraints by
repetition: two equal answers certify the truth, or a third gives the majority.
This also redundantly repeats some cells with no exact-low role. At most one
tiebreak is possible under the model. Outside this protected set every low
constraint resides in the pure V7 profile, as proved by the support partition
assertion; its unit-cell energy surcharge is (1−10⁻⁶)/(49·256) ≤ 1/(49·256).
One initially contrary far report is checked by two events, and a confirmed
high rejects. An accepted hidden high can occur in at most one far cell. The
37-column V201 plateau may report at most 1102 high labels. With at
most one error the true count is at most 1103, i.e. M+2 with M=1101. This contributes at most 2/(201²·256). Thus
k_x ≤ 3614393473/24132864000000 + 1/(49·256) + 2/(201²·256).
Both surcharges counted simultaneously are conservative. On a promised B
specimen the true collar/slab checks and ≤M true plateau count imply
acceptance even with one wrong response, including at the seam.

All response events including repeats are counted. A ≤455721. B ≤480181
+72·201+7(305+240)+3=498471 <3% of 256³, where the final 3 allows one
protected tiebreak and two separate far checks (conservative). The exact
established A lower / B upper ratio is greater than 12.74. These are
one-sided certificates, not the original two-sided interval-width claims.
Instrument biases, multiple errors, misregistration and persistent wrong
answers are outside the mathematical model. The replay includes an
out-of-model specimen whose falsely repeated collar label bypasses its check;
this is not an independently computed violation of the final scalar bound.

## Offline reproduction

Use Git and Python 3.10+ with NumPy (replayed with NumPy 2.3.5).
From this package directory, with the public source repository already
available as a local Git checkout, run the following in a POSIX shell.
The first setup command that installs NumPy needs package access only
if NumPy is not already installed; no network is used by the checker.

```sh
# Optional environment setup:
python3 -m venv .venv
. .venv/bin/activate
python -m pip install numpy

# Set UPSTREAM to the path of a local square-lattice-seven-site-bound checkout.
git -C "$UPSTREAM" show 3a046fa9c25015c304639a0dca0393ad9658b623:registered-probes/registered_probe.py > pinned_registered_probe.py
sha256sum -c SHA256SUMS
python -B check.py pinned_registered_probe.py > observed.txt && diff -u replay.txt observed.txt
```

The checker requires SHA-256
`a88bbb7002b7a37504a4a662099e1c5de61e3fdd396b3162aa0d0aa93a66ed15`
for the extracted file before executing it. It does not import a similarly
named file from the search path and does not bundle a second copy of upstream.
