# What pure stress and pure migration drives miss in a finite disconnection-rate model

Research draft, author checked, no independent review or experiment.

[Thomas and Trelewicz, Acta Materialia 309 (2026) 122093](https://doi.org/10.1016/j.actamat.2026.122093) study shear, synthetic migration, and combined forcing separately and find that nucleation and subsequent transport need not control the same mode. [Wei et al. (2019), JMPS](https://doi.org/10.1016/j.jmps.2019.103731) formulate a multiple-disconnection model with step height and Burgers vector. The independent-mode readout below is a deliberately restricted inverse model; it does **not** reproduce their interacting dynamics or identify actual nucleation barriers from the published simulations. It addresses what combined forcing can add even before those complications.

## Readout model

At one fixed temperature let each effective mode be a pair ±d, d=(b,h)≠0 in known conjugate units, and let its positive scalar effective rate weight be w. Aggregate modes with the same ±d. With normalized drive f=(shear,chemical drive), use the independent symmetric pair law
```
J(f) = Σ_i w_i d_i sinh(d_i·f) = grad_f Φ(f),
Φ(f) = Σ_i w_i cosh(d_i·f).
```
Here J has both net shear and normal migration components. This is a simplified independent detailed-balance pair ansatz with fixed weights, not an assumption that actual weights are force independent. Reversing a representative d leaves the mode unchanged, and internal mechanisms sharing d only give a summed w. All exact data below are signed curves, not a single slope.

## Exact ambiguity on the two standard pure drives

Use nine modes d_(ij)=(i,j) with i,j∈{1,2,3} and two weight sets w_ij^±=3±a_i a_j/2 for a=(1,−2,1). All weights are positive. On the pure first axis, each fixed i row has zero difference in its total weight and in its first moment in j. This makes **both** components of J equal for every stress value; on the pure second axis the analogous column conditions hold. The entire linear response tensor also agrees (as follows from equality on the two axes). Nevertheless the joint force potential difference equals one half the sum of products
```
L(s)L(t)+L(−s)L(−t),   L(s)=exp(s)(1−exp(s))²,
```
and differs on mixed drives. The leading difference is s²t² in potential and (2st²,2s²t) in measured flux. Thus even perfect separate raw response curves and both output channels do not resolve these hidden correlations between Burgers and step amplitudes. This weight construction uses an abstract positive integer mode library, not a claim those nine modes are realizable in one specified boundary.

More generally, no fixed finite collection of k force rays guarantees identification with **unrestricted** number and positions of modes. Choose a nonzero v_j perpendicular to the j-th ray. Convolve the k symmetric signed second differences δ_{v_j}−2δ_0+δ_{−v_j}. Its bilateral exponential transform is the product Π_j(2cosh(v_j·f)−2). Both that product and its gradient are exactly zero on every listed ray. Choosing |v_j|>4Σ_{l<j}|v_l| ensures the 3^k support tuples are distinct (in the difference of two tuples the largest index cannot be canceled by the sum of smaller vectors). Split the signed symmetric coefficients into positive and negative parts and pair opposite atoms into modes. Any zero atom adds only an irrelevant constant potential; drop it. A common known mode can be added to both models if necessary. Their gradients are then identical on the specified rays, but the product potential gradient is not zero everywhere, so the two models differ. At most (3^k−1)/2+1 modes in either model suffice; this does not prove a matching minimum number of rays or an adaptive lower bound. If a crystal supplies a specific finite library, arbitrary perpendicular v_j can be forbidden, and the general construction makes no claim for that library.

## Positive design with finitely many modes

Fix a direction u such that λ_i=|u·d_i| is positive and distinct across all modes in the specimen. Reorient representatives so λ_i>0. The scalar projected curve u·J(tu) has odd derivatives at zero
```
(u·J)^(2r+1)(0) = Σ_i w_i λ_i^(2r+2),   r=0,1,...
```
where derivatives refer to t. These are the ordinary moments of a positive atomic measure on λ_i² with weights w_i λ_i². For at most m distinct projected nodes, the first 2m such moments identify this measure within the finite-atomic class by Vandermonde injectivity on the union of the two candidate supports, or by a Hankel annihilating polynomial. Once nodes are known, the first m odd **vector** derivatives of J(tu) solve a Vandermonde system for w_i d_i λ_i. Since u·d_i=λ_i and λ_i>0, recover each weight and mode. This proves single-sweep recovery when the no-collision/no-zero prior holds for the candidate class. Without a verified prior an alternative could split one projection into several modes. Analytic continuum knowledge of the curve implies its derivatives exactly; interpolation at noisy small forces is a different issue.

If a known library has integer (b,h) with |b|,|h|≤B in correctly calibrated units, u=(1,1/(2B+1)) separates every nonzero mode up to ± and never has zero projection there: after integer scaling, differences have nonzero integer numerator, since a change of 1 in b exceeds the maximum possible correction from h. The same argument separates the opposite signs. If this library is known the scalar projection alone already labels each node. If the candidate modes are arbitrary but known to number at most m, choose any m²+1 distinct unoriented sweep directions. For each candidate at most m directions are zero-projection and at most 2 binom(m,2) directions cause magnitude collisions. At least one chosen sweep then shows exactly the true number of modes as distinct visible nodes. Use the sweep with the largest observed node count, identifiable from the exact scalar moment curves. Any other candidate matching all those observations has the same largest count, which equals its true number of modes as well, and cannot hide collisions in the maximizing sweep. This gives unconditional finite-class injectivity when both signed fluxes can be read. The bound is intentionally not claimed optimal; directions that nearly collide may produce ill-conditioned moment inversions, especially with a short drive window.

Run `python3 check.py | cmp - replay.txt`. The checker verifies exact rational-axis cancellations and a mixed response, plus bounded-library separation. This theory does not determine hop distances, reference-frame elastic response, nucleation versus migration waiting times, or the validity of uncoupled rates in a material. No priority or journal tier asserted.
