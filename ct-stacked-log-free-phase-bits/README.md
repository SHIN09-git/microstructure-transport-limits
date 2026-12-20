# The optimal stacked-material rates need no logarithm for ideal phase bits

Author-side self-check; this upgrades the [registered local-readout theorem](../ct-stacked-local-readout-complexity/README.md) from exact endpoints to **single exact phase-bit queries**. A query chooses one (x,z) and returns the actual noiseless phase, assuming exact registration, known layer ordering and prior uniform interface separation, fixed positive coefficients and β≥2 graph regularity as in the predecessor. Counting such bits rather than endpoint-returning columns, the same sharp deterministic Θ(n⁻ᵝ/²) and fixed-confidence randomized Θ(n⁻⁽ᵝ⁺¹⁾/²) rates hold. The exact-porosity and adaptive lower bounds already apply because an endpoint query supplies strictly more information than one bit at a chosen location.

## Remove the search logarithm by nesting the grids

Use dyadic horizontal grids h_ell=2^{−ell} times a fixed coarse scale. First obtain the coarse endpoint samples by a vertical grid with step strictly less than the known separation, then ordinary bisection to a fixed tolerance. Choose the coarse scale small enough that predicted brackets will contain at most one true interface. If all previous-level endpoint samples have absolute error at most c h_{ell−1}^β, local stable polynomial interpolation gives a predictor with uniform error at most C h_{ell−1}^β. At every fine node center the appropriate interface bracket at that prediction with half-width C h_{ell−1}^β. To reduce its half-width to c h_ell^β takes at most
```
ceil(log₂(C/c)) + ceil(β)
```
new bit queries per endpoint. This is a constant independent of level. The known sign orientation makes each bracket a monotone step search; if a query lands exactly on an interface, either boundary convention leaves the correct threshold in a closed half-bracket. At each level refine **all** its nodes as needed, including old nodes, so the interpolation precision induction holds. Summing the numbers of nodes over levels is O(h_ell⁻²), not a factor of the number of scales. This supplies the deterministic interpolation upper bound with the same bit rate.

## A single randomized bit estimates a stress-weighted residual

For the randomized correction, stop the structured initialization at h∼n⁻¹/² so the uniform error width per interface is w=C h^β. At a fresh uniform horizontal point, choose one of its 2p interfaces at random and sample z uniformly over the known width-2w bracket centered at its predicted height. Interpret the phase bit as B=1_{z below the true interface}, reversing it for the opposite orientation. The bracket is known to contain no other interface. Then
```
E[w(2B−1) | x, chosen interface] = true height − predicted height.
```
One phase bit thus gives an unbiased residual with absolute size w. Multiplying by the known stress coefficient and the reciprocal interface-selection probability 2p gives an unbiased estimator of the first shape variation summed over all interfaces. One can use the same bit for all six tensor loads. Hoeffding and the thin-strip remainder from the predecessor give O(h^β/√n+h^{2β−1})=O(n^{−(β+1)/2}) at fixed confidence. The randomized sampling uses fresh locations; it is not a claim that one deterministic bit recovers a subpixel height.

The proof does not cover label errors, geometric misregistration, finite allowed vertical coordinates, unknown phase topology, or the cost of solving the base cell problem. If the bits are noisy, the deterministic brackets are no longer certified and the unbiased noiseless readout cannot be used without changing the model.

`python3 check.py | cmp - replay.txt`, after `sha256sum -c SHA256SUMS`, checks the exact rational bracket arithmetic and residual identity. The material claim is the analytic reduction, not an experimental calibration.
