# Anisotropic laminate inversion needs directional rank as well as depth resolution

Author self-check. Uses the [matrix bending reconstruction](../graded-laminate-noncommuting-bending-inverse/README.md) in the ideal classical laminate model, not full three-dimensional stiffness imaging or a specimen trial. At retained thickness t a read is the **scalar projected compliance** v^T[t³ D(t)^(-1)]v for a calibrated unit moment direction v, with zero membrane force. The modernization t³ amounts to scaling the applied moment by known thickness cubed. Stress can be zero in the counterexamples. Full curvature-vector observations are different and are not charged as scalar projections here. Write p=d(d+1)/2 for the dimension of symmetric reduced-stiffness matrices.

**Fixed direction sets.** Even exact continuous-depth curves in fixed directions do not identify the modulus if their v v^T span a proper subspace of symmetric matrices. This remains true on smooth profiles, not just layered approximations. Conversely p independent projections supply the full normalized bending compliance matrix, and hence the full-depth reconstruction theorem applies.

**Finite adaptive budget.** For fixed d, uniform positive C^α modulus envelopes (0<α≤1) and absolute deterministic scalar read error ε, the optimal deterministic worst-case uniform error with N scalar reads is, up to class/dimension constants,

    max{(p/N)^α, ε^(α/(1+α))}.

Here sensitivity constants for the chosen polarization directions and d are held fixed; there is no dimension-uniform bound. The lower bound allows arbitrary adaptive choices of depth and direction but concerns a deterministic policy. It uses perfect responses outside a perturbed compliance window, not merely an approximate linearization.

## Realizable hidden compliance windows

Near a fixed positive constant reference Q_0, one may directly prescribe a smooth bending matrix curve D(t) close to D_0=t³Q_0/12, unchanged below a positive depth and with D′>0 in Loewner order. Indeed start the normalized matrix ODE on the unaffected portion, recover Q=A U^(−1) D′ U^(−1) A (here U=tA−B), and use finite-interval continuous dependence. Standard positive-state bounds persist for small perturbations. Integrating the actual section moments gives the same A,U; differentiation of its computed bending matrix gives the prescribed D′, with the same initial D. This realizes the entire proposed bending trace exactly.

For one compact depth window of width ℓ away from zero and symmetric H of norm one take a normalized compliance trace

    t³ D(t)^(-1)=12Q_0^(-1)+η ℓ^(1+α) χ((t−t_*)/ℓ)H

with small fixed η and a smooth compact profile χ having a nonzero derivative inside. Its D′ perturbation is O(ηℓ^α), and at a selected derivative point has norm ≥cηℓ^α for small ℓ by differentiation of the inverse, using uniform ellipticity. The ODE state discrepancy is O(ηℓ^(1+α)) even afterwards, because its forcing is confined to this window and it starts from identical states. In the formula for Q the leading D′ discrepancy is a uniformly conditioned congruence; changes in A,U are of smaller order. Thus ||Q−Q_0||∞≥cηℓ^α and the C^α prior is satisfied (the scaled derivative perturbation has bounded Hölder seminorm). Outside the window the prescribed **compliance** is exactly baseline, even though modulus differences may continue after it.

For fixed directions choose nonzero H perpendicular to all v v^T. This yields equality of all their compliance histories exactly. If there is at least one nonzero direction then H cannot be a nonzero scalar matrix. A baseline Q_0 can therefore be chosen not to commute with H. The resulting D matrices at an unaffected and an affected thickness need not commute, so this ambiguity is not intrinsically restricted to jointly diagonalizable depth moduli.

For an adaptive proposed policy, run the exact baseline. Partition a fixed middle depth range into interval windows of width comparable to p/N, in sufficient number that one window has fewer than p scalar queries. Choose H in the nullspace of their rank-one directions; any queries at that window boundary are automatically unaffected because χ vanishes there. All readings on that exact transcript remain unchanged including the queried directions by induction. This proves the p/N term, up to constants and for sufficiently large N relative to fixed p. For the noise term, all unit-direction compliance differences in the constructed full field are O(ℓ^(1+α)), so a common midpoint record proves the lower order when ℓ≈ε^(1/(1+α)). The rank bound at a fixed depth does not forbid using different direction sets at different depths; the statement is for finite total reads or fixed directions as specified.

## Matching upper bound

Spend p reads at each of n≈N/p regular depths (use standard polarization: all coordinates and pair sums), recovering the symmetric normalized bending compliance with uniformly bounded noise amplification for fixed d. Inversion gives w(t)=D(t)/t³. As in the continuum theorem, the needed data sensitivity is controlled by w and q=t w′, with q uniformly C^α in physical depth t. For two compatible noisy candidates, take differences of w between grid points separated by physical length comparable to h=max(1/n, ε^(1/(1+α))). The integral identity w(t_2)−w(t_1)=∫_(t_1)^(t_2) q(u) du/u divides by log(t_2/t_1) to give a weighted average of q, with bias O(h^α) and read difference ≤Cε/h because t≤1. For depths within O(h) of zero, q(0)=0 and the common Hölder bound handle the short no-read interval. w itself is close by interpolation, and d=w_v+3w then differs by the same order. The full-depth matrix stability theorem gives the upper rate. This is a class diameter argument; it neither measures a section exactly at zero thickness nor assumes an infinitely fine grid of measurements.

Run `python3 check.py | cmp - replay.txt` for exact small matrix projection examples and the query-count arithmetic. No particular commercial apparatus or actual lamina moduli were evaluated.
