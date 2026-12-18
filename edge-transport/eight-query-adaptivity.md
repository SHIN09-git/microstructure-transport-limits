# The first detectable word rules out a gain from adaptive phase reads at its order

Research draft. Two known two-phase periodic templates are equally
likely. The unknown specimen is translated by a uniform point of the
torus independently of the agent and the template choice. Each query
returns one binary phase label at a chosen point. Through the last
matched word order, arbitrary adaptive or randomized label queries
cannot give any advantage. At the first detectable order, even the
best adaptive query strategy gives the same Bayes advantage as an
explicit nonadaptive tuple for the known seven-deck gate pair.
The exact advantage shrinks by \((1-2p)^8\) for fresh independent
binary read errors with probability \(p\), and by \((1-e)^8\) for
revealed independent erasures with probability \(e\). This is a
strictly idealized phase-oracle and uniform-registration prior,
not an instrument claim. Full-template side information is allowed.

## Setup and statement

Let \(X_0,X_1\) be two binary indicators of a unit-volume periodic
torus, and \(T\) a uniform translation. Define \(D_k\) as the
supremum, over \(k\) ordered real offsets, of the total variation
distance of their two \(k\)-word distributions
\((X_c(T+x_1),\ldots,X_c(T+x_k))\).
One label query costs one read, repeated location queries count, and
the user may let each location depend on the previous answer symbols.
Public evaluation of the complete templates is free; it does not
reveal the specimen's translation. Assume \(D_j=0\) for \(j<k\).
For any strategy with at most \(k\) adaptive noiseless reads, the
maximum transcript TV, including independent random seed if used,
equals \(D_k\) as a supremum. At any smaller budget it is zero.
With i.i.d. bit flips of rate \(p\) fresh for each read even at
repeated points, the optimum becomes \(|1-2p|^kD_k\).
With independently revealed i.i.d. erasures of probability \(e\),
the optimum becomes \((1-e)^kD_k\). If both independently occur,
the two factors multiply.

## Proof for noiseless reads

Fix a deterministic query tree, or condition on its independent
random seed. Any terminal transcript \(w\) of length \(j\) fixes
an ordinary, nonadaptive sequence of locations: walk the tree
pretending the answer sequence was \(w\). The probability of the
actual transcript under each specimen equals the corresponding
\(j\)-word probability at this fixed tuple. This identity holds
despite adaptive decisions because matching the successive letters
forces the algorithm to choose exactly those locations. For
\(j<k\), the two probabilities are identical.

At a fixed \(k\)-tuple let \(a\) be the difference of the two all-high
probabilities. Every proper marginal matches. Inclusion-exclusion
therefore gives signed probability difference
\((-1)^{\#\{\mathrm{low\ letters}\}}a\) at every word. Thus the TV of
that \(k\)-tuple is \(2^{k-1}|a|\), so **every** depth-\(k\) leaf
in **any** deterministic adaptive tree has absolute probability
difference at most \(2^{1-k}D_k\). At most \(2^k\) such leaves exist.
Half the sum of their absolute differences is at most \(D_k\).
Integrating over the independent seed leaves this bound unchanged
and forgetting the seed cannot increase TV. A fixed tuple whose TV
approaches \(D_k\) attains the bound as a supremum; if the supremum
has a witness, a deterministic fixed tuple attains it.

## Independent binary errors and erasures

Along a fixed depth-\(k\) leaf, freeze its prescribed locations
and regard them as a nonadaptive tuple as above. The per-read noise
channel acts on the difference of the two ideal word distributions
for those locations. The signed vector is
\(a(1,-1)^{\otimes k}\); the symmetric binary channel maps
\((1,-1)\) to \((1-2p)(1,-1)\), so the absolute difference
of any leaf is reduced by exactly \(|1-2p|^k\). A shorter
leaf still has zero difference. The same binary leaf-count
argument proves the upper bound, and the optimal fixed tuple
achieves it. This treats repetitions as fresh conditionally
independent errors, not as a persistent bad pixel.

For erasures, a leaf with at least one erasure has fewer than
\(k\) nonerased locations. Its probability factors into the
translation-independent erasure-pattern factor and the probability
of just the nonerased letters at their fixed locations (with their
independent flip channels, if there are also flips). Erased true
labels are summed away and proper marginals match, so every such
leaf contributes zero. Among completely nonerased leaves there
are at most \(2^k\). Each probability difference is multiplied by
\((1-e)^k\), giving the result and fixed-tuple attainment.

## Exact materials instance and its prediction consequence

For the [nominal separated eight-stage gate pair](https://github.com/SHIN09-git/microstructure-transport-limits/blob/5a381db5f7b58317c7048e389097d53d28ea7b07/edge-transport/seven-deck-first-visible.md)
the first detectable order is \(k=8\) and the exact all-offset
supremum is \(D_8=128q/1080\), with \(q\) the total three-dimensional
volume of one stage's mutable set over all periodic copies in the
specimen. The axial witness attains it, so optimal equal-prior
Bayes success for eight noiseless reads is
\(1/2+64q/1080\); for seven or fewer it is exactly \(1/2\).
With the specified error and erasure models the excess over \(1/2\)
is multiplied by the corresponding factors above, with exact
attainment again. The Bayes decision chooses the template whose
word likelihood at the observed leaf is larger; ties carry no
information.

The direction-\(x\) effective conductivities of the two templates
are invariant under translation and can have a ratio larger than
any preset value by the permitted joint contrast/feature limit.
If a reported conductivity interval must have endpoint ratio
strictly below the template ratio, it cannot contain both true
possibilities. Any such prediction's equal-prior success probability
with this query budget is at most the stated Bayes classification
success. Conversely selecting a template and returning its exact
known conductivity (no PDE budget charged in this oracle model)
attains the bound. This is not a bound on arbitrary sensors,
unknown templates, nonuniform translations, spatially correlated
errors, or strategies with nine or more reads.
