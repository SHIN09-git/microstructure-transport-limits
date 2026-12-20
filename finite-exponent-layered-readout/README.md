# Finite-exponent bias in the ideal layered angular readout

Research note, author checked; not peer reviewed and no apparatus simulation. This complements the [angular limit](../layered-interface-angular-crossover/README.md) and the [ideal distribution inverse](../ideal-layer-law-recovery/README.md). It bounds the bias from finite p mathematically, but the angles can still be exponentially small; no claim of implementability or resolution at those angles.

Take a=a(x_1) measurable and 0<m=ess inf a<M=ess sup a<∞, normalized period one. Let ε=p−1>0, let E_p be the scalar cell energy, and write B_ε(t)=E_{1+ε}(e_1+t e_2). The exact normal energy is
```
J_0(ε) = E_{1+ε}(e_1) = ( ∫ a^(−1/ε) )^(−ε).
```
It satisfies J_0≥m and converges to m. Put D_ε = (J_0−m)+ ε log(1/ε). Constants below depend on known m,M, and only sufficiently small ε is considered. If |{a−m≤r}|≥c r^b for all small r with fixed c>0 and b≥0, then D_ε=O(ε log(1/ε)). The measure bound is sufficient and is not required for the a posteriori D_ε result.

Let μ be the law of a², G(y)=∫sqrt((z−y)_+)dμ(z) (defined on the whole line), and set λ=(1/2)log(y/m²) for m²≤y≤M². At y, read the finite-exponent tangential derivative at t=exp(−max{λ,ε log(1/ε)}/ε). Given n such reads with arbitrary additive absolute error ≤δ, an estimator based on an equally spaced y grid yields
```
W_1(μ̂,μ) ≤ C ( n^(−1) + δ^(2/3) + D_ε^(2/3) ).
```
Here m and M are supplied and all reads are derivatives of the specified scalar variational energy, not finite differences or generic mechanical observations. No lower bound in ε, inverse stability of exact finite-p curves, or algorithmic cost bound for derivative estimation is asserted. When the near-minimum content condition holds the last term is O((ε log(1/ε))^(2/3)).

## Proof: square the complementary tangential flux

At fixed t>0, the one-dimensional reduction in the angular limit note gives the multiplier J with positive x=x(s) and ∫x=1:
```
J = a x (x²+t²)^((ε−1)/2).
```
We always have J≤J_0 by integrating x≥(J/a)^(1/ε). For every κ<1, the set x>κ has positive measure; using that x↦x(x²+t²)^((ε−1)/2) increases and letting κ↑1 gives J≥m(1+t²)^((ε−1)/2). The clipping λ' = max{λ,ε log(1/ε)} ensures t≤ε and hence J≥m−C ε² uniformly. It also ensures e^λ' is bounded. From a near-minimum region of measure ≥c ε^b and a≤m+ε, the formula for J_0 gives J_0≤(m+ε)(c ε^b)^(−ε), yielding the announced sufficient bound.

Define w=t/sqrt(x²+t²)∈(0,1), q=a t^ε and S=a t(x²+t²)^((ε−1)/2)=q w^(1−ε); so B'_ε(t)/(1+ε)=∫S. The exact relation
```
J²+S²=q² w^(−2ε)
```
implies S≥sqrt((q²−J²)_+). For w≥ε² the extra square is bounded by C ε log(1/ε), since w^(−2ε)≤exp(4ε log(1/ε)). For w<ε² we can instead bound S≤M ε^(2(1−ε))≤C ε^(3/2), for ε≤1/4. Multiply by e^λ', put y'=m²e^(2λ'), square where applicable, and use |J²−m²|≤C D_ε. Since |y'−y|≤C ε log(1/ε), these inequalities yield for a suitable E=C D_ε, uniformly at every node,
```
G(y+E) ≤ R_ε(y) ≤ G(y−E)+C ε^(3/2),
R_ε(y)=e^λ' B'_ε(exp(−λ'/ε))/(1+ε).
```
Multiplication by the known e^λ'/(1+ε) preserves the readout error up to C. The proof does not compare the flux error only by a pointwise square root; the ordered horizontal translations allow the stronger integral bound below.

## Proof: grid-interpolated bias and inversion

For each atom z, the nonnegative function
```
W_z(y)=sqrt((z−y+E)_+)−sqrt((z−y−E)_+)
```
increases up to y=z−E and then decreases to zero at y=z+E (it tends to zero as y→−∞), has maximum √(2E), and has total variation 2√(2E). Its integral over [m²,M²] is ≤C E for E≤1: integrate the shifted difference using the primitive (2/3)(z−y)_+^(3/2) and bound the derivative of the primitive on the enlarged finite domain. On a mesh of width h, the integral of its piecewise linear interpolant is at most this integral plus h times the total variation. To see the last estimate, on each cell the interpolant differs from the function by at most the oscillation there and the cell integrates over length h. These inequalities survive averaging over z and also cover all endpoint atoms.

Compare the interpolant of the transformed noisy reads to the interpolant of the exact G values. The piecewise linear basis is nonnegative, so the L¹ error is O(E + h√E + ε^(3/2)+δ). The classical square-root kernel grid estimate proved in the ideal inverse note adds O(h^(3/2)) for interpolating G itself. Since h√E≤h^(3/2)+E^(3/2), the data are within O(E+δ+h^(3/2)) in L¹. Rescale to [0,1], choose a probability whose G is nearest in L¹ as in the ideal inverse note, and apply its exponent-2/3 stability inequality. This proves the rate. The constants may degenerate as the specified m,M scale or collapse; we only assert fixed 0<m<M.

## Reproduction and caveat

Run `python3 check.py | cmp - replay.txt`. The replay checks the squared identity and a conservative envelope in a two-layer example by direct solution of the multiplier at clipped locations; it is a float regression, not the source of the theorem. It also verifies separate coverage around the positive cutoff and its vanishing endpoint. The formula uses the actual m; a known upper bound for M can set the outer grid endpoint. Unknown m is not covered. The formula can interpret a mathematical derivative if supplied, but an arbitrarily small ε at fixed nonzero λ requests t=e^(−λ/ε), so this note does not imply a practical experiment.
