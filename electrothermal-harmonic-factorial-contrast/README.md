# The first distinguishing thermal harmonic can be factorially small

Author self-check, continuum ideal electrothermal model, not a hardware sensitivity or priority claim. This sharpens the [arbitrarily deep harmonic alias hierarchy](../electrothermal-arbitrary-harmonic-blindness/README.md) for its two-tone periodic profiles. It separates exact identifiability at high order from the magnitude one could hope to measure at any frequency in this model.

Keep h,κ,C>0, relative resistance law 1+αθ with α≠0, and r_phi(x)=b+d cos x+d cos(Mx+phi)>0, M≥2. The first difference between phases with distinct cosines appears at order 2M+1 per unit drive to that power. Define

    W_M(s)=sum_(ell=0)^M product_(p=1)^M [h+κ K_(ell,p)^2+2p C s]^(-1),

where K_(ell,p)=p for p≤ell, and K_(ell,p)=p−1−M for p>ell. These are the partial spatial-frequency sums when the single −M Fourier mode appears after ell copies of +1, and the last total-zero sum is not included (the last source factor belongs to the spatial output average). Upper/lower conjugate spatial words have identical weights. The exact first contrast equals

    ΔV_(2M+1)(s) = 2 α^M (d/2)^(M+1) (cos(phi)−cos(psi)) W_M(s).

This is the normalized Fourier convention with the spatial integral taken as the unit mean. It follows by the linear temperature-coefficient recurrence: the only phase-bearing words at length M+1 consist of one high mode and M opposite low modes, and their resolvent product is read at each partial sum.

## Uniform physical frequency bound and matching order

For s=iω every denominator has modulus at least its value at s=0. All weights are positive at zero; hence |W_M(iω)|≤W_M(0), strict for ω≠0. The same bound holds for any damping Re s≥0. There is no frequency optimization bypass of this amplitude bound. If only positive frequencies are admissible, the bound is approached in the steady limit.

At zero, the absolute nonzero spatial frequencies visited by a word are exactly 1,...,ell and 1,...,M−ell. Dropping h or retaining its effect via ∏_(k≥1)(1+h/(κ k²))≤exp(hπ²/(6κ)) gives

    exp(−hπ²/(3κ)) κ^(-M) binom(2M,M)/(M!)²
      ≤ W_M(0) ≤ κ^(-M) binom(2M,M)/(M!)².

The sum identity is ∑[ell!(M−ell)!]^(-2)=binom(2M,M)/(M!)². Thus after fixed geometric prefactors it is of order 4^M/[sqrt(M)(M!)²]; this is a factorial rather than merely geometric loss in M. At a fixed positive real Laplace s, one may keep a lower bound with additional factor exp(−2π sqrt((h+2MCs)/κ)) by bounding each temporal term ≤2MCs and using the product formula for sinh. No such coefficient-wise lower bound is asserted on the imaginary axis away from zero, where phases of the summands can cancel.

The actual voltage contribution also has the drive amplitude raised to the power 2M+1. The theorem does not compare noise with linear baseline, estimate device dynamic range, or exclude other geometry probes; it explains why resorting to arbitrarily high harmonic order is not a practical universal remedy even though exact identification holds in this particular two-tone family. Run `python3 check.py | cmp - replay.txt` for a rational word-product identity check against direct Fourier recursion.
