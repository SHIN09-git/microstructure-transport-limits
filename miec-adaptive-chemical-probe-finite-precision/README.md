# Finite precision limits adaptive chemical point probes with exactly matching impedance

Author-checked research note; not peer reviewed. The [known-form heterogeneous construction](../miec-spatial-electrical-spectral-signs/README.md) loses modal signs in electrical impedance. This note counts what an ideal chemical probe can recover when each reported value has a finite deterministic error bar. An unquantized exact-real number behaves differently.

## Statement

In the same bounded one-dimensional mixed-conductor prior, for every sufficiently large integer N there are exp(cN) admissible carrier profiles sharing the complete, exact electrical impedance and known weighted mean, with pairwise bulk L² distance ≥c₁ ε/N and a common H¹ bound. Every matched chemical point reading at any location x and any imaginary frequency iω (including DC) differs from a fixed common baseline there by at most C₁ ε/N^{3/2}. For point-read error at most η in each real coordinate, exact classification up to half the profile separation may require

    2 m log(2+C₂ ε/(ηN^{3/2})) ≥ c N + log(p)

to achieve uniform success probability p on the constructed family using at most m adaptively selected readings. Constants can be chosen independent of frequency, location, N and η for a fixed prior. The factor 2 permits two real coordinates per complex read, and can be removed for DC real reads. This is a worst-case bounded-error result, not a noise distribution or machine-precision limit.

### Construction

Use a block of N high even Robin modes n=N,…,2N−1 in the known operator of the previous notes. Give their derivative coefficients the common magnitude ε/√N and independent signs. Add the same small lower mode and mean to every profile. The electrical residues are squared coefficients and the high-frequency baseline is fixed by the same weighted mean and zero-frequency variance, so they are identical. Positivity and bounded H¹ norm follow as before. Greedily choose a binary code with Hamming separation ≥N/4 and size exp(cN), using the elementary Hamming-ball entropy bound. For any two selected sign words, the weighted squared primitive distance is Σ |Δa_n|²/λ_n ≳ ε²/N². Its two endpoint squares sum to O(ε²/N³), because each midpoint primitive at an endpoint is O(1/n²). Thus the bulk distance has the stated separation.

The chemical cross signal from the block is Σ a_n φ_n(x)/(λ_n+iω). The bounded normalized cosine modes, λ_n≳N² and |λ_n+iω|≥λ_n imply the uniform C₁ ε/N^{3/2} interval bound per real coordinate. This remains true if the probe chooses a new frequency or position after observing earlier responses.

### Decision tree under valid errors

For any chosen (x,ω), an adversary may round each coordinate of the block contribution to its nearest bin of width 2η, returning the common baseline plus that rounded value. This is a valid η-error point oracle. The number of possible outcomes per real coordinate is ≤2+C₂ ε/(ηN^{3/2}). For any fixed deterministic policy, at most the m-th power of the squared outcome count leaves are distinguishable. A single estimate at each leaf can be within half the separation of at most one codeword. Under the uniform codeword prior, the success fraction is bounded by leaf count divided by family size. Conditioning on the random seed and averaging yields the same bound for randomized adaptive policies; uniform success on each codeword implies that average bound. Taking logs yields the statement. This allows the policy full advance access to the common exact electrical spectrum.

For η=0, no finite alphabet exists: on any fixed *finite* collection of sign patterns, a generic single exact DC coordinate separates the patterns. For each pair, their difference as a function of x is analytic and not identically zero, so the finite union of their zero sets can be avoided. That mathematical property does not imply recoverability with finite precision.

Replay: python3 check.py | cmp - replay.txt. The checker verifies the leaf-cap calculation for one integer parameter example; the proof supplies a continuum family, not actual sensor data.
