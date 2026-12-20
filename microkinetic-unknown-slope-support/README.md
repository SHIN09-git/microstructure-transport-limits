# The reversible-ring DC curve can identify its unknown slope labels

Author-checked ideal extension of the [known-slope reversible ring](https://github.com/SHIN09-git/microstructure-transport-limits/blob/b372c2ccfc6e1657ffde4ea6c7bb77eb0c5fcc8e/microkinetic-reversible-ring-adjacency/README.md), not independently reviewed or measured. Same unicyclic family with exponentially biased forward rates and voltage-independent backward rates, equal signed transition charge and unknown common gain. Here the count n≥3 and positive forward slopes β_i are both unknown, but the β_i are assumed linearly independent over the rationals. This is a mathematical nonresonance condition, not an assumption about actual elementary step slopes.

The full exact steady DC curve then determines n, all β_i, the equilibrium bias, the undirected cycle and its scaled forward and backward edge rates as in the parent. Direction and the common gain retain the earlier ambiguity until appropriate AC data are added. No direct equilibrium readout or externally assigned activation labels are needed for this ideal exact statement. The extraction uses far-tail asymptotic coefficients; exact equality on a nontrivial interval is equivalent for model identifiability by real analyticity. This is **not** stable analytic continuation from noisy data or a claim that the forward-rate form remains physically valid at extreme biases.

## Positive inverse-current spectrum

Let B=Σβ_i and q₀=∏A_i/∏b_i. For sufficiently negative u the signed current is negative, and the parent tree formula yields the convergent positive series

    −1/I(u) = D(u)/(c n ∏b_i) · Σ_(k≥0) q₀^k exp(k B u).

The polynomial-exponential denominator D has a constant term and a positive coefficient for every forward-source block S of length k=1,…,n−1 contiguous in the cyclic order. There are no other source subsets in D. Write β(S)=Σ_(i∈S) β_i. The series support is therefore

    Λ = { k B + β(S) : k≥0, S empty or a proper cyclic block }.

Rational independence makes these exponents pairwise distinct: their integer coefficient vectors in β are k times the all-ones vector plus the subset indicator, and no two such distinct vectors agree. In particular Λ is locally finite, with a well-defined smallest unused exponent at each step. The coefficients are positive. Its constant and each subsequent exponent and coefficient are uniquely read from an exact far-tail trace by limits after subtracting earlier terms. For a rigorous extraction estimate, the remaining series at any fixed negative reference u₁ in its convergence interval is summable. Once the lowest remaining λ is factored out as exp(λ u), the higher terms tend to zero as u→−∞ by dominated convergence, using this summability at u₁. Hence logarithmic slope and the renormalized amplitude identify the leading term, and iteration recovers the whole support. Constants or normalizations of a physical instrument are not being inferred by this formal peeling step.

## The labels are elementary additive generators of the support

Call a positive λ∈Λ indecomposable if it is not the sum of two positive members of Λ. The indecomposable elements are exactly the β_i.

* Every β_i occurs as a singleton forward block. It cannot split as such a sum because each summand is a nonnegative integer combination of β, and rational independence would force the singleton coefficient vector to split into two nonzero vectors.
* A proper block of length at least two splits into a singleton and the remaining contiguous block; both shorter blocks occur.
* For k≥1 subtract B when the remaining term is positive. B itself splits into a singleton and its complementary contiguous block. Hence all nonzero kB+β(S) with k≥1 are decomposable.

The decomposition test is finite for any particular λ, because both smaller summands must occur among the earlier positive exponents. If n≤n_max is known as a bound, extracting the first n_max(n_max−1)+1 terms of Λ, counting the constant, suffices to identify all labels: every singleton is below B, and exactly 1+n(n−1) exponents (including the constant) are below B. Every decomposable term in the extracted initial segment is recognized using two earlier terms, so one does not need a bias measurement schedule of exponentially many points for this **different** idealized tail oracle. The asymptotic coefficients are not finite bias samples.

Once the labels and B are known, the coefficient ratio at B and zero is q₀, since D itself has no term at B. Therefore u_eq=−log(q₀)/B. Multiply the series by 1−q₀ exp(Bu), or simply keep its coefficients strictly below B, to recover the scaled D. The parent support and amplitude reconstruction then identifies the undirected adjacency and scaled edge data. The same DC reversal and gain transformations still produce equality, so removing the labels has not removed these genuine residual ambiguities.

## Limits

Resonant slope sets may lose this simple decomposition signature: even distinct subset sums do not stop a singleton from equaling two copies of a smaller slope (e.g. slopes 1 and 2). Close numerical exponents are especially problematic for tail identification. We therefore make no finite-noise, bounded-bias reconstruction claim for unknown slopes. No chemistry is inferred from integer independence; the structural statement instead identifies what is and is not possible under the exact law.

Run python3 check.py and compare replay.txt. It uses exact coefficient vectors rather than irrational numerical ordering for the additive support test and verifies the equilibrium coefficient ratio symbolically at the level of the series. No experimental rates are used.
