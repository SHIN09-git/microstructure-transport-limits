# Doubling or tripling thickness avoids every even Robin spectral-gap resonance

Author self-check, not experimental data or peer review. Improves the [common diffusion-clock inverse](../robin-common-diffusion-clock/README.md), where exact uniqueness from two plate traces was conditional on a gap nonresonance. This note supplies two simple fixed thickness designs that guarantee that condition at every positive symmetric finite exchange, and an exact counterpoint at larger integer thickness ratios. It uses the same linear one-dimensional slab and identical normalized surface exchange between the plates.

## Theorem
With positive finite symmetric Robin exchange h on both plates and otherwise unknown nonnegative initial loadings, choosing the second width **2L or 3L** makes all mass-visible nonzero gaps of the two Laplacians disjoint, for every h>0. Both choices also work for perfectly absorbing faces. Therefore with finite positive exchange one can recover h from the two log-tail ratio and then the whole common diffusivity clock exactly from the two full traces by the companion theorem (assuming the clock increases unboundedly). With absorbing faces the boundary is already known. For every integer m≥4, in contrast, there is at least one finite positive hL for which L and mL have a shared mass-visible gap. A shared gap by itself is not asserted to create an exact clock collision at that h.

## Scaled roots and the key gap monotonicity
Write x=hL/2. Even wavenumber phases z_j at the primary width, j=0,1,…, obey z_j=jπ+arctan(x/z_j). The eigenvalues are (2/L)² z_j². Introduce the interpolating a-roots
    Z_j(a) = jπ + a atan[x/Z_j(a)]   (0<a≤1).
They are uniquely positive by the scalar monotone equation. The shorter slab has z_j=Z_j(1). At the longer slab mL let W_k denote its even phase divided by m, so
    W_k=(k/m)π+(1/m)atan(x/W_k).
In particular W_(mj)=Z_j(1/m) and W_0=Z_0(1/m); its actual eigenvalues in the shorter normalization (2/L)² are W_k². Implicit differentiation shows
    ∂_a[Z_j(a)²] =
      2 Z_j(a) atan[x/Z_j(a)] / [1+a x/(Z_j(a)²+x²)].
For fixed a,x, this expression strictly increases in Z_j>0: z atan(x/z) strictly increases (atan v>v/(1+v²) for v>0), and the positive denominator decreases. Hence the nonzero gap Z_j(a)²−Z_0(a)² strictly increases in a, and
    W_(mj)²−W₀² < Z_j(1)²−Z₀(1)²   (j≥1, m≥2).
Every k≤mj is on this lower side. 

For m=2 or 3 and k≥mj+1, evaluate the defining W_k residual at z=Z_j(1). Its right hand side minus z is at least
    π/m−(1−1/m)atan(x/z)>0
because atan(x/z)<π/2 and m≤3. The root must satisfy W_k>z, while independently W₀<Z₀(1). Thus these k are all on the strictly greater side of the selected shorter-width gap. No equality is possible. At absorbing faces Z_j=(j+1/2)π and W_k=(k+1/2)π/m. The gap at k=mj is smaller; for k=mj+1 its difference from the shorter gap (divided by π²) is j(3/m−1)+2/m²>0 for m≤3. Higher/lower indices follow by monotonicity.

The proof even gives a strictly positive lower separation of *all* normalized gaps for x restricted to any compact positive interval and m=2 or 3. For k≤mj, the above gap derivative comparison is at least the j=1 difference, since the derivative increasing in Z_j makes the integrated difference nondecreasing in j. For k≥mj+1, a lower margin is Z₀(1)²−W₀²>0. Both margins are continuous and strictly positive on that compact x interval. This is not a finite-time inverse stability bound; initial coefficients and analytic extrapolation still matter.

## Larger integer widths genuinely admit resonance
For m≥4 choose any j≥1 and k=mj+1. As x→0 the shorter normalized gap tends to j²π²; the longer one tends to (j+1/m)²π², strictly larger. As x→∞ the difference divided by π² tends to j(3/m−1)+2/m², strictly negative for such m,j. Continuity gives some positive finite x with equality. The note does not claim uniqueness of that crossing or nonidentifiability of the clock at it. Arbitrary ratios such as √2 can create a positive exact clock collision in the absorbing limit, by the separate explicit construction, even though these integer safe choices cannot.

## Reproduce
python3 check.py verifies absorbing comparisons and endpoints exactly for a finite index set and illustrates the finite-h inequality and one larger-ratio root bracket. The theorem, including all frequencies, follows from the analytic comparisons above.
