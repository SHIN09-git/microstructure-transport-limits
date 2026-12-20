# Exact nonlinear cell load curves identify a layered coefficient law

Research note, author checked, not peer reviewed. This is an exact uniqueness statement for a single-layering direction and a known scalar power law; it does not identify layer order or a heterogeneous constitutive exponent. It complements the [finite-exponent angular bias theorem](../finite-exponent-layered-readout/README.md), using a different loading protocol and supplying no noise guarantee.

Let 0<m≤a(x_1)≤M be measurable with period one. For known p>1 define the effective scalar cell energy
```
E_p(e) = inf_{u per} ∫ a(x_1)|e+∇u|^p .
```
For every fixed p≠2, the exact restriction v↦E_p(v e_1+e_2) on any nonempty open subinterval of v>0 determines the probability distribution of a. For p=2 the exact full angular response generally does not determine it, even for four fixed possible positive weights.

## Proof

Transverse averaging yields the mixed-load energy `B(v)=min_{∫x=v} ∫a(1+x²)^(p/2)`. Its multiplier pJ obeys J=a x(1+x²)^((p−2)/2). Let f be the real inverse of w↦w(1+w²)^((p−2)/2). The forward map is real analytic and strictly increasing onto the line, with derivative (1+w²)^((p−4)/2)(1+(p−1)w²)>0. Its inverse is real analytic locally at every real argument. The normal average and energy derivative satisfy
```
v(J)=∫ f(J/a),      B'(v)=pJ(v).
```
On compact real J intervals with a∈[m,M], the inverse is analytic on an open neighborhood of the compact argument interval, by the local complex inverse theorem and uniqueness on overlaps near the real line. Integrating its bounded holomorphic representatives on smaller neighborhoods shows v(J) real analytic. Its derivative is strictly positive by direct differentiation; differentiation of the minimized energy is justified by this parametrization and ∫x=v. Thus equality of energies on an open v interval gives equality of v(J) on an open J interval and then on all positive J by real analytic identity; in fact it suffices to know the exact mixed curve arbitrarily near v=0 with an accumulation point there.

Write α=(2−p)/2. The classical Lagrange inversion formula at J=0 gives
```
[J^(2k+1)] v(J) = (1/(2k+1)) binom(α(2k+1),k) ∫(1/a)^(2k+1).
```
The binomial is defined by its falling product, with value 1 for k=0. It can vanish only if α(2k+1) is an integer in {0,…,k−1}. If p>2 the upper argument is negative, so all coefficients are nonzero. If 1<p<2 and α is irrational, none vanish. If α is rational with reduced denominator r, then the subsequence 2k+1=2rj+1 never has an integral upper argument (r≥3 as α∈(0,1/2)); choosing it avoids all vanishing coefficients. Use r=1 in the all-nonzero cases.

Let z=1/a and write μ for its probability law. We know all moments of the finite measure ν defined by pushing z μ(dz) forward under z↦z^(2r): its j'th moment is ∫z^(2rj+1)dμ. Compact interval moment determinacy follows by polynomial density in continuous functions on the interval; divide by z after inverting the strictly increasing power map. This recovers μ and hence the law of a, with no inference of spatial order.

At p=2, E_2(e) is the quadratic layered cell: its normal coefficient is the harmonic mean of a and all tangential coefficients are the arithmetic mean. The probabilities on weights 1,2,3,4 with uniform coefficients plus or minus (−1,6,−9,4)/40 are positive, distinct, sum to one, and give both equal means. Therefore they produce exactly the same E_2 for every load. They can be realized by piecewise-constant layers with those respective thicknesses.

## Reproducibility and boundaries

Run `python3 check.py | cmp - replay.txt`. The rational replay verifies the p=2 null pair and samples Taylor coefficients including a p∈(1,2) with real zero coefficients and a provably nonzero subsequence. For literature context, [Furer, Idiart and Ponte Castañeda, exact results for weakly nonlinear composites](https://doi.org/10.5802/crmeca.66) discuss forward nonlinear effective potentials; verify the inverse statement separately from this forward literature. The proof here is elementary once the exact mixed multiplier is available. It does not claim precision, priority, or a general inverse theorem for nonlayered homogenization.
