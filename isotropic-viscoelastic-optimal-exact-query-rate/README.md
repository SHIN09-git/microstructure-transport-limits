# Optimal exact query rate for contrast extrapolation

Author-checked research note; not peer reviewed. This is the noiseless finite-query counterpart to the [harmonic-measure noise exponent](../isotropic-viscoelastic-harmonic-measure-noise-exponent/README.md). It assumes the same normalized isotropic scalar Laplace contrast model and exact real evaluation, not laboratory precision.

Use w=(1−√(1−x))/(1+√(1−x)), and write K=[0,k] for the accessible band, target w*>k. For at most N deterministic (possibly adaptive) exact contrast queries in K, the optimal worst-case target error is sandwiched, for sufficiently large N, by

    c D^N ≤ error_N ≤ C N² D^N,
    D = (w*−k)/(1−k w*) ∈ (0,1).

The known fraction f∈(0,1) is fixed. This gives exact exponential rate D even if the lower-bound observer chooses queries adaptively. No randomized lower bound is asserted. Nearly clustered exact contrasts near the strongest permitted contrast k achieve the rate; this is not a good prescription for finite-noise data.

### Upper: zeros near the accessible endpoint

For the difference of two consistent models, set H(w)=ΔM(x(w))/(1+w)². It is analytic in the unit disk and |H(w)|≤C/(1−r)² on |w|=r<1. At the selected N distinct nodes w_j take H(w_j)=0. Divide H by their Blaschke factors for the radius-r disk:

    b_j(w)=r(w−w_j)/(r²−w_j w).

On the radius-r circle each factor has modulus one, and all poles of the quotient are removable inside by the data equalities. The maximum principle gives |H(w*)|≤C(1−r)^{-2}∏|b_j(w*)|. Choose all nodes distinct in [k−O(1/N),k] and r=1−1/N. For large N each factor equals D+O(1/N) uniformly; the product is at most a constant times D^N. With the known normalization at w*, the diameter of the compatible target values has the stated upper bound. Picking the midrange is a valid abstract prediction algorithm.

### Lower: exact indistinguishable paths

Run any deterministic N-query protocol on the reference θ(v)=f, and record its chosen nodes (omit duplicates, or keep them without harming the bound). Form the finite real-coefficient Blaschke product

    B̃(w)= w ∏_j (w−w_j)/(1−w_j w).

Use the positive-density perturbation from the harmonic-measure note: it produces θ_± that have exactly the reference M values at every queried node, preserve the given f, and have target difference a fixed positive factor times |B̃(w*)|. Although these perturbation densities need not themselves be binary, use the [finite-data realization theorem](../isotropic-viscoelastic-finite-contrast-aliases/README.md) including the target to obtain exact rational physical responses in the lamination closure for both. Thus on either candidate the actual query procedure follows exactly the reference path. Since w_j∈[0,k], each factor at w* is positive and at least D, by direct differentiation in w_j. With at most N nodes the target difference is therefore at least cD^N. This is an exact-information limitation, not a finite-precision estimate.

Replay: python3 check.py | cmp - replay.txt. The arithmetic check verifies the direction of the pseudo-hyperbolic distance inequality over an exact grid.
