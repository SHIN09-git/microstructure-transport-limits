# What steady current reveals when reversible exits are not proportional

Author-checked model result, not independently reviewed or measured. This tests a different reversible family from the [common-branch model](https://github.com/SHIN09-git/microstructure-transport-limits/blob/421e694add4a41e37761e6f8b40e4fb0321a410a/microkinetic-reversible-common-branch/README.md). Classical cycle-flux background: [Derrida (1983)](https://www.lps.ens.fr/~derrida/PAPIERS/1983/jsp1983-vitesse.pdf). We use a purely specified forward-biased rate law here; not a general solution for Butler–Volmer kinetics or a fit to any real catalyst.

There are n≥3 states. From a source i, forward exit is a_i=A_i exp(β_i u) and backward exit is b_i>0 **independent of u**. The positive slopes β_i are known as labels, and all their subset sums are distinct. Each forward/backward jump counts equal opposite charge, with unknown common constant gain c. The ring order, amplitudes and backward rates are unknown. Background current, series resistance and transport are not included.

Then the full steady current determines the **undirected cyclic adjacency** and all scaled forward amplitudes c A_i. It also determines one scaled backward parameter per *undirected edge*. Precisely two orientations, with corresponding assignments to source-specific backward rates, remain; a common time/current scaling is free as well. The normalized intrinsic high-frequency direct admittance distinguishes the two orientations, and the first dispersive coefficient then fixes c. This is different from the larger DC ambiguity in the proportional common-branch model.

## Directed-tree current and the DC reconstruction

Let T_r be the sum of directed spanning tree weights pointing into root r, and D=ΣT_r. In a ring the paths to root r are specified by cutting one undirected bond. For k=0,…,n−1, the k forward sources are the k consecutive predecessors of r; all remaining nonroot sources go backward. The corresponding product has those k factors a_i and all other nonroot factors b_i. In particular a_r T_r−b_next(r) T_next(r)=∏a−∏b by cancelling the terms that extend a forward block by one; the uncancelled products are the all-forward and all-backward ones. Hence p_r=T_r/D has constant bond net current j=(∏a−∏b)/D, proving both stationarity and the claimed flux formula. Measured I=c n j.

Write β_sum=Σβ_i and let u_eq be the unique real zero of I, available from the exact full trace (or supplied by a separate equilibrium observation). Then q₀=exp(−β_sum u_eq)=∏A/∏b and the function

    [q₀ exp(β_sum u)−1]/I(u) = D(u)/(c n ∏b)

determines exponential coefficients for the n−1 and n−2 source subsets. Distinct known subset exponents allow coefficient separation by the exponential zero-count; even any 2^n−1 exact distinct nonequilibrium biases suffice given u_eq (there are at most that many known proper-subset exponents). We do not say this schedule is efficient for large n.

For the forward source subset omitting only r, the coefficient is q₀/(n · cA_r), so every scaled forward amplitude is read off. A forward subset omitting the unordered pair {r,i} has nonzero coefficient exactly when the pair is an undirected bond: its root must be r and its single backward source next(r)=i, or vice versa according to orientation. In that orientation the coefficient is

    q₀ (c b_i)/[n (c A_r)(c A_i)].

Thus the support recovers the ring edges and the coefficient recovers the scaled backward rate attached to the edge; its attribution to an endpoint depends on direction. Reversing the ring and taking b'_r=b_next(r), while retaining A, leaves D exactly unchanged: for a given contiguous forward block S, the old complement of S and its forward endpoint root equals the cyclic shift by next of the new complement and reversed endpoint root. Thus the products of backward factors match. The zero-forward term also matches since the b multiset is merely rotated. The numerator products are unchanged. There are exactly two possible cyclic orientations of the recovered undirected simple cycle, modulo rotation.

## The direct AC coefficient distinguishes orientations

Only forward rates respond directly to potential, since b_i are constant. Hence

    Y_∞/I = [Σ_i β_i a_i T_i]/[n(∏a−∏b)].

In the numerator the forward source block now includes its root from the multiplying a_i: a proper nonempty block T carries coefficient β_(last of T) (∏_(i∈T) A_i)(∏_(i∉T)b_i). Compare the two known orientation candidates from DC at any common convenient gain. If some b_i changes when shifted one step, the singleton coefficient changes, since β_i>0. If all b_i are equal, an adjacent two-element block coefficient changes, since the last label swaps to the other endpoint's distinct slope. Thus the rational-in-exponentials plateau functions are different and a generic measured bias distinguishes them. A rigorously bounded finite list can instead use the usual exponential zero-count on the difference of their numerators. Ideal parallel capacitance does not alter this real high-frequency plateau.

After the direction is known, the first z⁻¹ coefficient of Y_F/I is proportional to 1/c when evaluated from the identified scaled rates. To check that it is not identically zero, write f_i=a_i p_i and j the bond flux. The steady relation gives f_i/j=1+(b_next/a_next)(f_next/j). At large positive u all these backward ratios tend to zero uniformly over the finite ring, so f_i/j→1. The linear-response state source per unit δu has coordinate β_prev f_prev−β_i f_i, while the current readout at fixed bias has row a_i−b_i. The normalized z⁻¹ coefficient is their dot product divided by n j. Its leading large-u term is a_i(β_prev−β_i)/n at the unique maximum β_i; no other terms have that exponent asymptotic order. This is nonzero. Consequently a bias with a nonzero modeled coefficient determines the gain c, after which the unscaled rates follow. Capacitive subtraction or finite-frequency fitting requires its own model checks as in the previous notes.

## Limits and replay

The theorem assumes a highly informative known slope label set, no subset-sum collisions, positive slopes, an equilibrium reference, and voltage-independent backward exits. Global charge convention and known bias coordinates are necessary. The special law should not be mistaken for microscopic detailed balance with potential-independent adsorption energies, and no atomistic chemistry names are inferred from the algebra.

Run python3 check.py and compare replay.txt for an exact rational four-stage tree solve and reversal test at three synthetic biases. It verifies the DC edge credentials and direct AC distinction, not an instrument calibration.
