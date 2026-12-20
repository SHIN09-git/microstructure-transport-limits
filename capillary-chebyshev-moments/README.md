# Sharp capillary permeability recovery from bounded-range inverse-radius moments

Author-checked model theorem, not peer-reviewed or experimental. The companion [high-frequency counterexample](https://github.com/SHIN09-git/microstructure-transport-limits/blob/549c8af88ccda088e878062ed48fa495468a32b4/dynamic-permeability-matched-jets/README.md) lacks a uniform ratio of maximum to minimum pore radii. Here a prescribed radius range restores exponential recovery. The underlying Chebyshev series is classical; the observation model, exact physical multiplicities, matching rate and limitations are specified below.

## Observation model and result

In the straight circular capillary model, fix an axis and let φ be its known pore cross-section area per unit total cross-section, with a known radius interval [a,A], 0<a≤A. The area-weighted distribution µ gives a tube of radius r weight proportional to r². Its unweighted contribution to static no-slip permeability is πr⁴/8, hence 8 k/(φ A²)=Eµ[(r/A)²]. Put β=A/a, and for β>1 normalize u=A/r∈[1,β], x=(u−c)/d, c=(β+1)/2, d=(β−1)/2. Suppose the n normalized moments Eµ[T_j(x)], j=1,…,n, are each reported to bounded error ±δ (a deterministic box), or exactly when δ=0. The constant moment is known. Ordinary exact inverse-radius moments through n are equivalent data by a triangular polynomial change of basis; noise on raw inverse moments or high-frequency coefficients is not assumed equivalent.

Write q=(√β−1)/(√β+1). At fixed β>1, worst-case additive uncertainty of the normalized permeability is of order

    min(1, (n+1) q^(n+1) + δ),

uniformly in n≥1 and δ≥0 up to constants depending on β. For n=0 the exact range is [β⁻²,1]. If β=1, k is determined by φ and the common radius. Since the normalized permeability is in [β⁻²,1], fixed-β relative uncertainty has the same order. The lower order is attained to constants by actual integer tube bundles with mutual common scale and porosity, with the shared absolute scale allowed to vary with n; this is not a claim at one fixed strictly positive minimum radius with arbitrarily many tubes fitting in one unit cell.

## Direct upper estimator

For D=√(c²−d²)=√β the Poisson kernel gives

    1/(c+d cosθ) = (1/D)[1+2 sum_(j≥1)(−q)^j cos(jθ)].

Differentiate in c holding d fixed (the locally uniform absolutely summable series and its derivatives justify it; dq/dc=−q/D). For f(x)=(c+dx)^(-2), the Chebyshev coefficients are

    α_0=c/D³,    α_j=2(c/D³+j/D²)(−q)^j, j≥1.

Estimate E f by the degree-n series evaluated on the reported moments. As |T_j|≤1 the normalized absolute error is at most

    2 q^(n+1) [(c/D³+(n+1)/D²)/(1−q) + q/(D²(1−q)²)]
    + δ sum_(j=1)^n |α_j|.

The series of absolute coefficients is finite at fixed β. Intersect with the trivial known interval. In particular only normalization and a known compact size range are used; no reconstruction of the pore-size distribution, no finite-frequency stability or measurement-cost guarantee.

## Exact-data matching lower bound and realization

Set N=n+1 and x_j=cos(jπ/N) for j=0,…,N. Put a signed weight proportional to (−1)^j, with half endpoint weights, and normalize so each sign has total mass 1. The primed discrete cosine sum of (−1)^j cos(kjπ/N) equals N when k is an odd multiple of N, and zero otherwise. To see this, sum exp(i(k+N)jπ/N) over all 2N equally spaced angles, pair the j and 2N−j terms, and divide by two. Thus the two probability measures match all degree ≤n moments. Their f means differ by 2|sum_(ℓ≥0) α_((2ℓ+1)N)| ≥ 2|α_N|, since the surviving coefficients share sign.

Rationalize the nodes u_j=c+dx_j by perturbing within [1,β] while preserving their order. Use weights proportional to 1/∏_(i≠j)(u_j−u_i), normalized by positive mass. These annihilate every polynomial of degree ≤N−1 by the same Lagrange-coefficient identity used in the high-frequency note. At the original nodes they are precisely the alternating half-endpoint weights: in x coordinates the nodal polynomial is proportional to (x²−1)U_(N−1)(x), with derivative of equal alternating magnitude in the interior and twice that magnitude at the endpoints. Hence rational approximants preserve at least |α_N| by continuity. With rational support and rational positive masses, choosing integer tube counts proportional to mass times u_j² realizes the weights exactly at radii proportional to 1/u_j. Uniform common replication and shrinking as in the companion note packs each integer bundle in the periodic cell at the same φ, with the same ratio cap β and a common known (rescaled) radius interval. Three orthogonal copies give the same construction for isotropic transport. The exact data do not determine static permeability faster than the claimed rate.

## Noise lower bound

For ideal probability measures take masses mostly at x=−1 and move a fraction η=min(δ,1/2) to x=+1 in the second measure. Every observed moment changes by at most 2η, so a single common reported vector within the error boxes exists; their normalized target difference is η(1−β⁻²). Rational approximants within the interval and rational moved mass comparable to η, never larger than η, again realize this with actual integer tube counts. Small normalized reported-moment noise therefore contributes a necessary linear uncertainty, even with arbitrary n. Taking the larger of the two lower bounds gives the sum up to a factor of two. This does not estimate noise in the instrument, solve the moment extraction problem, or imply that an analog device directly returns Chebyshev moments.

## Reproduction

Run `python3 check.py | cmp - replay.txt` in this directory. The selected approximant coordinates are rational; moment and permeability gap checks use exact arithmetic. The replay is a finite diagnostic for the construction, not a fluid solver or an experiment.
