# Periodic finite-graph weak duality, checked in Lean

For any finite directed list of oriented edges (including parallel edges
or loops), enumerate the vertices without repeats and include every edge
endpoint. The potential is one number per quotient vertex. Thus for an
edge across a periodic seam the potential still uses the two quotient
vertices, whereas the affine load is separate edge data and need not be
an exact gradient. Each unoriented physical edge should be enumerated
once for the usual undirected energy convention.

The divergence convention is incoming minus outgoing. With edge current
q and vertex potential p, the Lean theorem `periodicCancellation` proves
that the sum of q*(p(head)-p(tail)) equals the vertex sum p*div(q), hence
vanishes for a conserved current. Its proof explicitly exchanges the two
finite sums and uses the one-hot identity on the no-repeat vertex list.
Here the equality to the vertex sum is established directly in the proof;
the outward statement assumes zero divergence and gives a zero sum.

For each edge, a/D denotes positive rational conductance and b/D its
reciprocal. A single positive D exists for any finite collection of
strictly positive rational conductances (take a common multiple of the
denominators of all conductances and reciprocals). The exact relation
is a*b=D². Similarly write affine loads, trial potentials, and trial
currents with a shared positive denominator Q. With x the integer-scaled
affine drop plus the oriented trial potential difference, the edge square
(a*x-D*q)² proves the scaled bound

    2*D*q*x - b*q² ≤ a*x².

The finite cancellation removes the trial potential from the dual sum
in `weakDuality`. Dividing both sides by the positive D*Q² gives the
physical graph functionals; division by vertex count and squared loading
norm additionally gives the normalized conventions of the companion paper.
These divisions and the existence of a common scaling for rationals are
explained here; the formal theorem itself is stated entirely over integers.

## Relevance to the 12³ sparse-wire example

In the 12³ graph set Q=10⁹ for the rounded integer witnesses, orient edges
toward the positive coordinate neighbors, and set the scaled affine load
to Q times the corresponding coordinate of the macroscopic load. The
lower dual edge numerator on unit-conductance high-high A edges (taking
the factor D out of the numerator) is exactly 2*Q*d*q-q². It is zero
elsewhere for the stated supported test flow. For B the separate primal test
sets high-high drops to zero and uses upper weights 2s across mixed edges,
s across low-low edges. The number of sites is 1728; the squared norms are
3 and 2 for (1,1,1) and (1,-1,0), respectively. The resulting directional
lower and upper numbers in that example require the actual 12³ witnesses.
This package does **not** certify those witnesses or the eigenvalue
reduction by cyclic symmetry. It does not resolve the continuum transfer,
any PDE, minimum area cuts, or physical measurements.

As an end-to-end worked instance, the package proves that a three-vertex
periodic ring with conductances 1, 2, and 3 has optimal scaled energy
3564, exhibiting a nonconstant periodic potential and a nonzero circulating
dual flow. This checks all hypotheses and both witness values in the
kernel. Here D=6 and Q=11, so the unnormalized graph energy is 54/11.
This independent small ring example does not substitute for the 12³ graph.

## Replay

Lean 4.24.0, Std only. No custom axioms, sorry/admit, or native decision
procedure. With Lean on PATH:

    sha256sum -c SHA256SUMS
    lake build
    lake env lean GraphDuality.lean

The source prints all public theorem axiom dependencies.
