# Exactly what two-face electrical admittance can identify in a finite anisotropic stack

Author-checked linear electroquasistatic model; not independently reviewed, not a device test. [Onsager et al.](https://doi.org/10.1002/aelm.202400848) distinguish an electrically inferred effective layer from the smaller nanotube-poor region visible in SEM. [Gandy et al.](https://doi.org/10.1111/jace.16981) simulate microcontact geometry and thickness sensitivity. The [prior single-layer note](https://github.com/SHIN09-git/microstructure-transport-limits/blob/b0b35fdf3d3aac9e961e6597521b60152573b92d/surface-admittance-depth/README.md) handles finite modal identifiability and an exterior matched interface. Classical [pseudodepth equivalence](https://academic.oup.com/gji/article/140/1/11/707806) and [layer stripping](https://doi.org/10.1016/j.jappgeo.2016.06.014) motivate the analysis. The present claim characterizes the exact ambiguity with **both** faces observed and a finite number of temporal excitations. It does not infer actual specimen depths.

## Statement

A planar finite stack consists of finitely many constant layers with transverse isotropy about the normal; each layer has positive, frequency-independent tangential and normal conductivities (a,b), and a positive nondispersive scalar permittivity ε common to its tangential and normal components (ε can differ across layers). The ideal data are the full oriented two-face Fourier-mode potential-to-current matrix for every positive lateral wavenumber k. Merge consecutive layers with the same unordered conductivity pair {a,b} and the same ε to form canonical runs. In each run record that unordered pair, ε, and the total physical thickness in each orientation, merging the two totals into one if a=b.

The exact data over all positive temporal frequencies identify **precisely the ordered runs and these totals**, not the ordering or subdivision of orientations inside a run. In fact two generic positive temporal frequencies suffice, with all k still used; if at most J runs are known, any J+1 distinct positive temporal frequencies suffice by selecting two with the largest recovered run count. In particular some internal interface positions remain undetermined even with noiseless two-face whole-boundary data, unchanged known exterior coatings and known total specimen thickness. This is not a statement about finite isolated lateral edges or full Maxwell induction.

## Why no arrangement inside a run can be seen

At a fixed ω, write T=a+iωε, N=b+iωε, κ=√(TN), and q=κ/N, using the passive branches, Re κ>0 and Re q>0. The mode potential satisfies (N u')'=k² T u. For the state (u,N u'/k), transfer across thickness h is

    [[cosh(k hq), sinh(k hq)/κ],
     [κ sinh(k hq), cosh(k hq)]].

This follows by exponentiating the first-order system; potential and normal flux remain continuous across interfaces without a sign change in the state. All layers in one run have the same κ(ω); their transfer matrices therefore act in the same two eigendirections and multiply by adding the arguments k hq. The two orientations use reciprocal values q and 1/q. Thus their total transfer depends only on the totals of physical thickness in each orientation. Arbitrary reordering within the block leaves all transfers, and hence both-face admittance, exactly unchanged. This also persists if adjoining layers or known exterior linear contact relations are retained unchanged: they compose with the same block transfer or solve the same boundary operator equations. At k=0 use the continuous static cross-plane limit from the actual potential/flux states.

## Why generic data identify everything else

Two distinct canonical triples can have equal κ(ω) at at most one positive ω. Indeed κ²=ab−ω²ε²+iω ε(a+b); equality at two distinct positive ω forces equality of ε, the product ab and sum a+b. Thus except at finitely many accidental adjacent collisions, the κ runs at this ω coincide with the canonical runs. In any contracted run at one ω the optical length is d=sum hq, with Re d>0.

Use the measured two-face matrix to impose a synthetic linear termination at the back with entering admittance k c, where c is fixed real and positive. The resulting front measurement is determined by the two-port via scalar elimination. It exists uniquely by positive real energy. Because all material κ have positive imaginary part at positive ω, the last reflection into c is never zero. Normalize the resulting current-to-voltage admittance by k, calling it m(k). For the first run with parameters κ,d and following input m_next(k), the two eigendirections give

    (m(k)−κ)/(m(k)+κ) = exp(−2kd) (m_next(k)−κ)/(m_next(k)+κ).

The real parts of the loads and κ are positive, so the physical denominators do not vanish. High-k decoupling, proved sequentially from the same identity starting with the known terminating c, gives m(k)→κ. The rightmost ratio tends to a nonzero constant by maximality of the run. If R(k) denotes the left side, then for each fixed δ>0, R(k+δ)/R(k)→exp(−2δd); all δ fix the complex d without a phase alias. Undo the exponential and the fractional transform to peel the first run and repeat. Termination is recognized by equality with the constant c. Accidental matching simply contracts adjacent blocks; among J+1 sampled frequencies, at most J−1 can contain any such collision. Hence the two frequencies with maximal recovered run count are uncontracted. Their uncoupled lists align by oriented order.

From the two κ² values in each aligned run extract ε² and ab from the two real values, and ε(a+b) from an imaginary value. The positive ε and the quadratic roots give the unordered {a,b}. For one positive frequency, the known complex d = H_+ q+H_- /q determines the two real orientation totals uniquely if a≠b, because q²=(a+iωε)/(b+iωε) is not real. If a=b, q=1 and d is the total thickness. Thus there is no further degree of freedom in the advertised observations.

## Scope and reproduction

The stratification is piecewise constant and exactly planar, the constitutive model is linear, and continuous arbitrarily large spatial k is used for exact identification. Stable layer stripping at finite noisy k, actual microcontact edge effects on a finite sample, material dispersion, depth-dependent dielectric anisotropy and independent known orientation constraints require more analysis. If one conductivity ordering is known throughout every run, internal orientation permutations are no longer available. In the model without that extra knowledge, increasing the number of modes or switching electrode patterns alone cannot recover their depth order.

Run `python3 check.py | cmp - replay.txt`. It checks two-port equality for a non-reversed permutation between identical exterior layers, recovery of the two orientation totals, and a separate exact integer-parameter accidental collision. The complex arithmetic is illustrative; the identities above provide the proofs.
