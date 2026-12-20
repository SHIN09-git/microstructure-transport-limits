# A second electrode terminal makes depth unique, not stable over a finite band

Author-checked inverse lower bound, not independent review or a statement about experimental EIS noise. The [electrode rail model](https://github.com/SHIN09-git/microstructure-transport-limits/blob/4ba257a0274967c7b4fcd625b8b48c90fbefe5ff/electrode-rail-depth-ambiguity/README.md) distinguishes the usual cross-rail spectrum from an additional electronic-only terminal excitation. Ideal whole-spectrum data from both identify the profile. Here even **all** bounded terminal excitations observed over a fixed finite q band have a conditional inverse limitation. The construction preserves monotonicity, known total resistivity, the two rail totals and the first moments.

## Uniform noisy separation lower bound

Use the known separable shunt model and T=1 in resistance-depth units, with fixed positive conductivity bounds. Fix an H^s a priori class with s≥2 and sufficient room around the smooth strictly monotone baseline. For each large integer N there are two admissible profiles with L² distance of order N^(−s), identical exact ordinary cross-rail spectrum, yet maximum absolute impedance difference at all |q|≤Q and all |b_0|,|b_T|≤B of order at most

    C N^(−s−1/2) (C_Q/N²)^N.

Any prescribed finite Q,B are allowed. Differencing mixed-current impedances cancels the common singular 1/q term; at q=0 read differences by continuity. Thus deterministic absolute data uncertainty δ cannot guarantee profile recovery better than order

    (log log(1/δ)/log(1/δ))^s

for small δ, even granting a continuum of noise-bounded observations and arbitrary adaptive selection of terminal settings in that set. This lower bound does not claim a matching upper algorithm, or a specified detector/instrument error distribution.

## Construction

Let ℓ(t)=1−t be the ordinary endpoint interpolant, and set θ_base(t)=3/4−t/2 plus a very small common sin(πt). Then θ_base−ℓ is antisymmetric about t=1/2 except for that one reserved symmetric mode, outside the perturbations below. Use the orthonormal sine modes indexed by odd n_j=2N+2j+1, j=0,…,N, with Dirichlet λ_j=(π n_j)². Let ℓ_j be the corresponding coefficient of ℓ; each is nonzero and of order 1/N. Set x_j=1/λ_j and choose real weights w_j proportional to

    1 / ∏_(k≠j) (x_j−x_k).

By the leading-coefficient identity for Lagrange interpolation, ∑ w_j x_j^k=0 for every 0≤k≤N−1. Define h_j=w_j/ℓ_j and choose the common scale so ||h||₂=ρ N^(−s) for a small fixed ρ>0. Let θ_±=θ_base±h. The perturbations have bounded H^s norm, uniform derivative at most Cρ N^(3/2−s), and vanish at both endpoints, so both profiles are strictly monotone and stay in a fixed positive interval below 1. Since the coefficient of the constant function on each odd mode is 2ℓ_j, ∫h=0 by the k=0 cancellation. Its reflection symmetry then gives ∫t h=0. For known constant total resistivity these imply equality of the two separate rail totals and first physical moments. The reserved symmetric baseline mode prevents the samples from just being rail reversal partners.

In the usual spectrum, every changed odd coefficient of θ−ℓ flips sign. Moreover the offset ∫θ(1−θ) is equal, since its differing term pairs h only with 1−2θ_base, whose antisymmetric and low symmetric modes are orthogonal to h. Thus the ordinary equality is exact. At terminal endpoints b_0,b_T the odd sine coefficients of the linear interpolation are (b_0+b_T)ℓ_j. The difference in the arbitrary terminal spectra is therefore

    4(1−b_0−b_T) ∑_j w_j/(1+q x_j).

For |q|≤Q, the first N terms of the geometric expansion at zero sum to zero, and the remainder is bounded by C (Q max x_j)^N ∑|w_j|. Cauchy–Schwarz gives ∑|w_j|≤C N^(-1/2)||h||₂. This proves the finite-band uniform estimate, with no sign or symmetry assumptions on complex q within the band. Choosing N a sufficiently large constant times log(1/δ)/loglog(1/δ) makes the uniform difference ≤2δ. The adversarial errors can then present the same midpoint for every reading, so at least one profile incurs L² error at least half their separation. The argument works for any adaptive readings confined to the band because it matches the midpoint on the whole requested set.

## Exact finite nonadaptive data are also insufficient

For any fixed finite list of M chosen complex spectral parameters (and arbitrary bounded endpoint settings), replace the barycentric weights by a nonzero real vector on 2M+2 or more high odd modes annihilating the real and imaginary parts of ∑ w_j/(1+q_l x_j) for each l, as well as ∑w_j. Take modes high enough to avoid any specified poles, and then normalize small as above. A nonzero real solution exists by dimension counting. Thus any such fixed finite exact set cannot identify the profile. This exact finite-design argument is not applied to adaptive, noiseless parameter selection.

Run `python3 check.py | cmp - replay.txt`. The script checks exact rational cancellation and finite-transform values, using the rescaled parameter q/π² in the synthetic example. It neither fits battery data nor estimates a cell's tortuosity.
