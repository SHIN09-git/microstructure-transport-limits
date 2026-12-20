# Exact number of complex rheology readings for finite passive spectra

Author self-check; exact, noiseless identifiability, not practical conditioning or experimental validation. Rational interpolation is classical (see e.g. [Mayo–Antoulas](https://doi.org/10.1016/j.laa.2007.03.008)); this note records sharp worst-case counts inside the **positive passive** scalar model, with endpoint knowledge explicit. It supplies a finite exact observation replacement for complete curves in [temperature tomography](../viscoelastic-temperature-tomography/README.md).

Consider C(s)=C0+sum_{j≤n} wj s/(s+rj) with C0>0, wj,rj>0; combine repeated rates. A complex observation is storage and loss at one strictly positive angular frequency, C(iω). For any choice of distinct positive frequencies:
- If either limiting modulus C0 or C∞=C0+sum wj is known beforehand, n complex observations determine the response among ≤n-mode spectra. This cannot be improved even if **both** endpoints are known.
- If neither limit is known, n+1 complex observations are needed and suffice.

For uniqueness, a difference of two candidate real rational functions has numerator of degree ≤2n after placing over a common denominator of degree ≤2n. Each agreed C(iω) gives both conjugate roots. A common C0 contributes the distinct root s=0, while a common C∞ drops the numerator degree at least once (also if the actual common denominator degree is <2n). Without endpoint information use 2n+2 roots. These arguments can be applied to explicit interpolation: pad denominators to degree n and monic, solve real linear equations for real numerator and denominator coefficients, with leading coefficient fixed by known C∞ or the constant term tied by known C0. At exact consistent data a solution exists; after cancelling common factors all solutions give the same rational function by the same cross-multiplication root count against a true candidate, even if a particular unreduced candidate vanishes at a sampled numerator and denominator simultaneously. Without presumed consistency this does not enforce/passively approximate noise.

## Sharp even under strict positivity

Choose 2n distinct positive rates 0<r1<...<r_(2n). To defeat n−1 frequencies and match both endpoints, form

    F(s) = s product_{k=1}^{n-1} (s²+ωk²) / product_{j=1}^{2n}(s+rj).

It vanishes at 0, at infinity, and at all sampled iω. Each simple residue at -rj is nonzero; its sign is alternating since the numerator has the same negative sign at each -rj and the derivative of the denominator alternates. Set dj to minus the residue divided by rj. Then F(s)=sum dj s/(s+rj): the poles and residues match and the difference is constant by degree, and both sides vanish at 0. Therefore sum dj=0 and the positive and negative coefficients supply separately n strictly positive modes. Choose one common C0>0, and if needed scale F by a positive factor to realize any prescribed total increment. The resulting curves are different by nonzero F, yet have identical endpoint values and the n−1 measured complex readings.

To defeat n frequencies when neither endpoint is fixed, remove the factor s and use n positive-frequency factors in the numerator, so degree=2n. The residues still alternate (now numerator positive throughout the negative real axis). The same decomposition is F(s)=F(0)+sum dj s/(s+rj); choose positive relaxed baselines with this difference. Thus both curves remain passive and coincide on all n complex readouts but not generally at either endpoint. For both constructions n≥1 and empty products are one.

The conclusion concerns exact complex readings, not real loss or storage alone, and supplies no claim of uniformly stable recovery under noise. If the physical model may have a broad spectrum, the count is inapplicable. Run `python3 check.py | cmp - replay.txt`.
