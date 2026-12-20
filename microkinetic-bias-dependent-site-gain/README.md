# Cycle identification with an unknown bias-dependent active-site gain

Author-checked microkinetic result; not independently reviewed or fitted to data. The [prior irreversible ring model](https://github.com/SHIN09-git/microstructure-transport-limits/blob/7e0ba0d852d958f253c95ebe3a90a450dbdf3178/microkinetic-cycle-order/README.md) assumes constant gain over bias. Here an unknown positive differentiable active-site gain c(u) may change instantaneously with the applied control. The idea responds to the distinction between geometric and electroactive area and active-population artifacts in kinetic interpretation; e.g. [Rigor and Reproducibility in Electrocatalysis](https://doi.org/10.1021/jacs.6c09028). This is a specified algebraic multiplier, **not** a model in which sites are physically recruited with unknown internal occupancies or have extra nonequilibrium dynamics. Faradaic output continues to count all transitions equally in a single irreversible ring.

Let a_i=A_i exp(β_i u) with positive A_i and distinct β_i. Pure DC cannot even fix the rate multiset if c(u) is free. Nevertheless if the intrinsic normalized admittance exposes its full denominator degree n−1 at the observed biases, the finite bounded-frequency data recover n, the multiset of absolute A_i and β_i, and the cyclic order. An arbitrary ideal parallel capacitance per bias is harmless for the exact rational identity (not for real bandwidth). Once the rates are known, c(u) follows pointwise wherever I_ss(u) is measured. Full denominator visibility is generic in the stated ring parameters, but its failure is substantive and not automatically ruled out by a good fit.

## What the free gain changes

The single-site steady flux is j=(Σ 1/a_i)^(-1), and actual I_ss=c(u) n j. For any positive steady target curve one can choose c(u) to match it with any positive hypothesized rates. Linearizing the product and dividing by I_ss gives the normalized admittance

    Y_F/I_ss = c'(u)/c(u) + (1/n) Σ v_i,

where v_i solve the same transition perturbation equations as in the constant-gain model. Thus the varying, **instantaneous** gain adds an unknown bias-dependent *constant in frequency*, not new poles or a first dispersive term. An ideal parallel capacitance contributes an additional unknown multiple of z. DC normalization uses the measured current at the same bias. Nothing here extends to dynamical multiplicative mechanisms that themselves introduce poles.

## Exact finite recovery by the denominator

The intrinsic monic common denominator is

    D(z) = [∏(z+a_i)−∏ a_i]/z
         = z^(n−1) + (Σ a_i) z^(n−2) + … .

Adding a constant or a linear function of z cannot remove an actual pole. If n≤n_max, n_max distinct positive imaginary samples at each bias uniquely fix the whole rational expression within the class: equality after cross multiplication gives a real polynomial of degree ≤2n_max−1, which must vanish at the n_max sample points and their conjugates. The reduced monic denominator then gives n from its degree and Σa_i from its next coefficient; at n=2 that coefficient is the constant next to the leading z. The full-degree assumption is what permits reading Σa_i, not merely the existence of a rational fit.

At 2n_max distinct bias values with full visibility, the recovered trace Σ a_i(u)=Σ A_i exp(β_i u) identifies the absolute exponential rates by the usual real-exponential zero-count. At any n of those biases read the coefficient of z⁻¹ in the already identified rational expression. It is (1/n) Σ A_i exp(β_i u)(β_prev(i)−β_i), unchanged by the free gain derivative and ideal capacitance. Exponential independence identifies its coefficients; divide by A_i/n and add β_i to recover predecessors with no unknown global gain. Finally c(u)=I_ss(u)/(n j(u)). This is finite exact identification, not a claimed optimal count or a finite-noise conditioning guarantee near cancelled poles.

## Why full visibility is generic but optional as a prior

The denominator order drops if dynamic poles cancel in the scalar normalized readout. At u=0, writing M=diag(A)(P−I) with prev permutation P, the intrinsic transfer is a sum of components of z(zI−M)^(-1)β. To see that full degree is possible for every n, take A_n=0 temporarily and order the other positive rates strictly increasing around the cycle. The limiting M is triangular after placing state n first; its eigenvalues are 0,−A_1,…,−A_(n−1), all simple. A right eigenvector at −A_k can be chosen with state n and all states before k zero, coordinate k equal to one, and coordinates for k<i<n satisfying v_i=A_i v_(i−1)/(A_i−A_k)>0. Thus the equal-current observation sees every nonzero eigenmode. For small positive A_n these eigenvalues and nonzero observations persist. Choose β outside the finitely many left-eigenvector annihilator hyperplanes and the equal-slope hyperplanes. Every nonzero residue is then nonzero. Positive distinct β are possible because an open positive orthant is not covered by those hyperplanes.

The resultant for pole cancellation, equivalently a Hankel-rank condition on the dispersive coefficients, is an analytic function of parameters and bias. The construction makes it nonzero at a point, so its vanishing is exceptional, not a necessary identity of the model. For parameters visible at one bias, full visibility fails only at isolated biases within a connected analytic interval. Conversely in the degenerate equal-slope family the whole intrinsic admittance may be flat, and no denominator reconstruction should be claimed. Genericity does not guarantee safe numerical margin from cancellation.

Run python3 check.py and compare replay.txt. The exact rational test uses a four-state example where the dispersive Hankel matrix has full known rank; it verifies recovery of the rate sum and vanishing of the change in the dispersive coefficient under arbitrary constant/linear frequency additions. No electrochemical data or gain law is fitted.
