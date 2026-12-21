# Same diffraction and linear tensor, different weakly nonlinear constitutive response

Research draft, author-side checked. With the [exact effective-tensor and two-point matched pair](../ct-matched-effective-hotspot-tensor/README.md), even adding the same arbitrarily weak local superquadratic conduction law to both phases produces markedly different **bulk** nonlinear responses. There is a sharp two-parameter rounding/nonlinearity crossover. In the unrounded corner model the nonlinear correction can scale like beta^0.336 for a quartic energy, while its exact linear-tensor twin has an ordinary order-beta correction. This is a convex scalar conductivity law, not a material failure criterion, an optical Kerr fit, or a claim of laboratory measurements.

## Model and statement

At fixed affine load e=(1,1), write \(u=e\cdot x+\chi\) periodic up to the affine term, and
\[
 W_i(\epsilon,\beta)=\inf_u\int_{\mathbb T^2}
   \big(\tfrac12\sigma_{i,\epsilon}(x)|\nabla u|^2
        +\tfrac{\beta}{p}|\nabla u|^p\big)\,dx,\qquad p>2,\quad\beta\ge0 .
\]
The two coefficients come from the smooth eps-rounded, full-linear-tensor-matched half-volume fixtures. For eps=0 one can also choose an unrounded parameter with exact tensor equality by the same intermediate value argument. The high and low conductivities are fixed 25 and 1. Let \(\gamma=(4/\pi)\arctan(1/5)\), \(q=1-\gamma\), \(p_c=2/q\), and for beta>0 set
\[
 r_\beta=\beta^{1/((p-2)q)},\qquad R=\max(\epsilon,r_\beta).
\]
For all sufficiently small eps,beta (including eps=0 with the unrounded angular model), the excess energy of A is comparable to
\[
 W_A(\epsilon,\beta)-W_A(\epsilon,0)\asymp
 \begin{cases}
  \beta, &p<p_c,\\
  \beta[1+\log(1/R)], &p=p_c,\\
  \beta R^{\,2-pq}, &p>p_c.
 \end{cases}
\]
B has an order-beta excess uniformly. The constants depend on fixed fixture geometry, contrast and p, not on eps,beta. At eps=0 the supercritical exponent is \(2\gamma/[(p-2)q]\); for p=4 it is between .335 and .337. If eps dominates r_beta, the supercritical excess has the familiar linear-in-beta form but a coefficient growing like eps^{2-pq}. The linear references of A and B match exactly; the comparison is in the first nonlinear increment, not in a residual linear anisotropy.

## Exact excess identity and linear-field growth

Let u_0 minimize the linear energy for the specified sample. For any competing affine-periodic u the exact difference of linear energies is
\[
 W_{\rm lin}(u)-W_{\rm lin}(u_0)=\tfrac12\int \sigma|\nabla(u-u_0)|^2
\]
by the linear weak Euler equation. Adding the nonlinear part gives a lower-bound tool that does not linearize the actual nonlinear minimizer. Jensen also gives \(\int|\nabla u|^p\ge |e|^p\) for every competitor.

The matched-hotspot proof gives \(|\nabla u_{0,A}|\lesssim(\max(r,\epsilon))^{-q}\) near the one junction, with bounded field off that disk. On each sufficiently small annulus r to 2r with r>=M eps, its L² norm is at least c r^gamma. Both estimates are uniform along the starred far-field family from which the determinant-matched parameters are chosen; the first angular coefficient stays strictly positive on its compact full parameter interval. The lower annular bound comes from the unrounded first angular projection and the global O(eps^gamma) rounding error, with M a sufficiently large fixed number. The corresponding B field is uniformly bounded. None of these are extra regularity assumptions on the nonlinear solution.

## Upper bound: either keep the linear solution or cut the corner field

When eps>=r_beta use the actual rounded linear field as trial. Its pth moment near the junction is bounded by a constant, a logarithm, or O(eps^{2-pq}), according to the three regimes. This includes the contribution of the eps core, where the peak bound applies. For eps<r_beta retain the linear field away from a fixed multiple of r_beta and smooth it to a constant inside. The cutoff's quadratic cost relative to u_0 is O(r_beta^{2 gamma}), by the local energy bound and the scaled Poincaré inequality; the transition field is O(r_beta^{gamma−1}). The latter follows from the annular linear gradient bound and the O(r_beta^gamma) oscillation in the cutoff disk (sum dyadic annular variations; gamma>0), so the modified pth moment has the same integral estimate with lower cutoff r_beta. The balance
\[
 r_\beta^{2\gamma}=\beta r_\beta^{2-pq}
\]
then gives the upper claims, also when eps=0. In B simply use its bounded linear solution.

## Lower bound: the annular dichotomy

At an annulus r to 2r with r>=M R, either the difference field from u_0 has L² norm at least half the ideal annular norm, or the competitor itself has L² norm at least half. In the first case the quadratic term costs at least c r^{2 gamma}; in the second Hölder bounds its nonlinear contribution below by \(c\beta r^{2-pq}\). Since r>=r_beta, the first cost is at least a constant times the second. Taking r=M R yields the supercritical lower bound. At p=p_c the second cost is order beta on every disjoint dyadic annulus from M R to a fixed small radius, yielding the logarithmic factor; include the baseline lower beta by Jensen. Below p_c Jensen alone suffices, and B always has this same lower order. The comparison is uniform for eps and beta at fixed p, not an assertion obtained by first taking one limit and discarding the other.

For fixed eps>0 the exact one-sided derivative at beta=0 is \(p^{-1}\int|\nabla u_0|^p\). The upper bound uses u_0, and the lower follows from the exact excess identity, L² convergence of minimizer fields to u_0, and lower semicontinuity in Lp under the uniform p-moment bound from the trial. Thus the fixed-eps perturbative coefficient itself separates for p>p_c (and logarithmically at the threshold), whereas the unrounded model replaces that divergence by a fractional/power-log law. This clarifies which small-parameter limit is being used.

The relation of weak effective nonlinear coefficients to moments of linear fields is classical; see [Bergman's original weak-nonlinearity treatment](https://www.sciencedirect.com/science/article/pii/0378437189903002). The increment here is the parameter-uniform excess estimate and its application to samples with both exact oriented two-point data and their whole linear homogenized tensors matched. The checker verifies the exponent identities and rational brackets only; no physical nonlinear conduction coefficient is inferred.

    sha256sum -c SHA256SUMS
    python3 check.py | cmp - replay.txt
