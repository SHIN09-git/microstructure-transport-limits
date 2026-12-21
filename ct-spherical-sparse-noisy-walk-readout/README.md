# Estimate exact dilute-sphere diffusion by a few noisy weighted walks

Research stage, author-side proof. This is a positive readout for the [spherical deck hierarchy](../ct-spherical-deck-predictive-hierarchy/README.md) requiring no complete deck. Assume a registered finite catalog of candidate centers (known positions, uniform radius epsilon, pair separation d), each either occupied by a sphere or empty. Occupancy bits may have conditionally bounded nonanticipating errors, with known correctness gap g>0, as in [the phase decoder](../ct-stacked-nonanticipating-phase-noise/README.md). In a quantitatively dilute regime defined below, q physical bit reads suffice for a fixed-confidence directional effective-diffusion error O(f_*/sqrt(q g²)), where f_* is the volume fraction if **every candidate** were occupied. The constant does not count the number of candidate sites explicitly; the dilute criterion, known catalog and proposal preparation matter. This estimates the exact continuum coefficient in the stated sphere model, using weighted free-sphere reflection paths, rather than replacing physics by a fitted two-point feature or a dipole truncation. No scanner-cost, high-packing, or general correlated-label-without-gap claim.

The probabilistic Neumann-path principle is classical (see [Forsythe–Leibler](https://doi.org/10.1090/S0025-5718-1950-0038138-X)); the terms here are exact spherical layer transfers, their occupancy measurements and the nonanticipating readout. Work to evaluate a known transfer operator or prepare the catalog is not part of the bit count.

## 1. Exact masked operator and deterministic dilute test

Let b_i∈{0,1} be the unknown catalog occupancy. On scaled mean-zero sphere densities the exact corrector equation, writing mu_i=0 at vacant sites, is
```
mu_i = b_i u_0 + b_i sum_j R_ij mu_j .
```
Here u_0 is the isolated density under unit driving e, and R_ij is the known transfer followed by isolated inversion D, using the periodic regular self block for i=j. There is no unknown geometry in a transfer kernel except whether the corresponding sites are occupied. The exact directional coefficient is the unit-host coefficient minus epsilon³/V times the sum of fixed bounded directional pairings ell(mu_i), as in the energy-density identity. All quantities are relative to the periodic cell volume V (epsilon³ is proportional to single sphere volume).

Find positive weights W_ij≥||R_ij|| with row sums S_i≤rho≤1/2, valid even if every site is occupied. This is a verifiable sufficient condition, not intrinsic necessity. For a fixed rectangular torus of unit-scale diameter it can be ensured by W_ij=C epsilon³(1+dist(i,j)^-3) off diagonal and C epsilon³ on the known regular self block. In a d-separated catalog there are O((r/d)^3) candidates in a dyadic ball of radius r; summing over shells gives rho≤C (epsilon/d)^3[1+log(1/d)] when d is small, after enlarging the class constant. This does not ignore collective interactions at fixed volume fraction in arbitrary packings. Choose p_ij=W_ij/S_i. Then ||R_ij/p_ij||≤rho. Catalog setup may require geometry work not counted as bit reads.

## 2. One random masked reflection path

Let M be the catalog size. Sample i0 uniformly, and subsequent indices along p. Independently draw L with P(L=j)=(1−r)r^j, r=1/2. For each **occurrence** along this walk query and decode its occupancy. Use a decoder Z_t with exact conditional mean b_{i_t}, and conditional second moment at most 1+v, v=1/10. [The private-continuation phase decoder](../ct-stacked-nonanticipating-phase-noise/README.md), after a fixed increase in initial repeats, supplies this uniformly with expected O(g^-2) physical reads per occurrence. This does not presume local calibration or independence of successive observed labels; the oracle must not know any undisclosed continuation coins, and the actual-position correctness gap must hold conditionally on the complete observed past. Repeated coordinates get a fresh decoding block rather than multiplying one noisy estimate by itself.

For a path, return a correction estimate (with the sign of the energy-density formula)
```
− (epsilon³ M / V) / P(L)
  * ell( (R_i0,i1 / p_i0,i1) ... (R_iL-1,iL / p_iL-1,iL) u_0 )
  * product_{t=0}^L Z_t .
```
For a fixed sampled path, conditioning successive decoding blocks gives the exact product of true occupancy bits in the mean. Summing over the sampling probabilities and L recovers every term of the masked resolvent; no partial deck is assumed. The conditional variance argument also works after earlier sampled walks, even if the oracle adapts in history: the conditional mean is the same true correction for every walk. For L=j the matrix product norm is ≤rho^j, and the product's second moment for decoded occupancies is ≤(1+v)^(j+1). After summing the length law, the geometric ratio in the second-moment bound is rho²(1+v)/r≤0.55. Thus the second moment is O(f_*²) (with f_*=4pi epsilon³ M/(3V)); absolute interchange is justified by summability or Cauchy–Schwarz. The expected number of index occurrences is two. Using the same route geometry on the fixed polarization loads also estimates the tensor.

With m walks the centered outputs are martingale differences, so their average mean-square error is O(f_*²/m). For a fixed physical budget q, run a planned m=floor(c q g²) and abort with an inconclusive result if actual reads reach the cap, coupled before any abort to the indefinitely allowed procedure with the same private coins. Markov bounds this failure by a small constant by taking c small; Chebyshev gives the promised error threshold at fixed confidence without conditioning a possibly biased estimator on not aborting. The uncapped estimator is unbiased; the capped procedure is only a finite-budget guarantee. The norm constants need not remain useful as the radius/gap leaves the asserted dilute range.

## Reproduction

Run `python3 check.py | cmp - replay.txt` and `sha256sum -c SHA256SUMS`. The exact checker compares a finite masked matrix resolvent against partial path sums, verifies signed transition weighting on that toy, and checks the analytic variance-ratio constant. It does not perform a tomography experiment or compute full transfer operators for an actual specimen.
