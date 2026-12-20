# A binary electrothermal pair invisible through seventh order

Author self-check; ideal periodic series conductor, not experiment or claim of having discovered the combinatorial patterns. This applies the reflection-equivalent-four-count example of [Mandereau et al., Discrete phase retrieval in musical structures](https://doi.org/10.1080/17459737.2011.608820), §4 example in Z36, to electrothermal harmonics. Unlike the earlier [binary pair matched through fifth order](../electrothermal-binary-seventh-split/README.md), equality here uses **reflection-symmetrized** word statistics. The thermal operator is assumed homogeneous and reflection invariant, with uniform sink and never any directed heat transport.

The high-resistance sites in a 36-site thermal ring are
    S={0,1,2,3,4,5,7,10,12,15,19,20,22,23,24,25,27,28}
    T={0,1,2,3,4,5,6,9,14,17,18,19,21,22,24,26,27,29}.
They are not related by either rotation or reflection. A complete directed k-count labels ordered relative displacements x=(x2,...,xk) from a basepoint. The symmetrized count combines x and −x (only one term if x=−x modulo 36). The pair's symmetrized k-counts match at each k≤4 including repeated positions, but ordinary directed four-counts need not, e.g. offsets (1,3,5) give 4 versus 3. This distinction is essential.

## Which observations the equality controls

With homogeneous reflection-invariant thermal coupling, the weak-drive voltage coefficient at electrical order 2j+1 is a translation- and reflection-invariant homogeneous polynomial of degree j+1 in r (reference resistance quantities). This follows from the recursive heat equation with spatially uniform current and common analytic temperature law, since uniform time evolution and local multiplication preserve those symmetries. Thus any term can be grouped with both its rotations and reflected copy, and the coefficient depends only on the (j+1)-point **symmetrized** correlations. For r=b+dχ, lower order coincidences are enough to handle constant baseline terms. The equality applies to any spatially uniform bounded drive waveform in the weak-amplitude expansion, not just a single sine; in particular all linear, third, fifth and seventh harmonic curves agree in this fixed model. This argument would not justify seventh equality with a directed thermal drift or a fixed labeled, spatially asymmetric heat probe.

## Exact ninth-order difference

For r=1+χ, α=h=κ=C=1 and relative resistance 1+αθ, write G_(2p)=(I+Δ_N+2p s I)^(-1). The normalized ninth coefficient is r^T G8 diag(r) G6 diag(r) G4 diag(r) G2 r. Its S−T difference at s=0 is −2593732735/387005921604; at positive real s=1 it is −12835443425945604685053726565864/41645097450286410267227980908191358135. These explicit rationals prove distinct analytic response curves, hence separation on sufficiently small physical nonzero frequencies since the steady limit is already nonzero. A real sinusoidal experiment still incurs ninth-power weak-drive signal loss; no instrument claim is made.

The finite symmetrized word checker takes the minimum of displacement tuple and its sign reversal as the label, covers all ordered offsets and repeated sites, and verifies the eighth-thermal/ninth-electrical recursion independently of those counts. Run `python3 check.py | cmp - replay.txt`. The example extends the binary hierarchy by one stage; it does not assert arbitrary-depth binary ambiguity, nor that all binary patterns become identifiable from a ninth harmonic.
