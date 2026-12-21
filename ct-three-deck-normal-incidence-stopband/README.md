# A true one-dimensional stop band is not fixed by the complete three-point law

Research draft, author-side checked. Two lossless layered, binary, equal-volume, periodic continua have exactly the same phase words through three points at every real offset. Still, their squared-frequency stop-band widths near periodic Bragg order 33 differ by a factor greater than four at any contrast increment 0<eta<=10^-9. Both gaps are of order eta²: these are very small absolute gaps. The theorem is for normal incidence, not a practical filter or a band gap uniformly over transverse momenta. Its companion [square-corner result](../ct-equal-deck-bloch-splitting/README.md) was only local in two-dimensional momentum. No priority, experiment, or engineering tolerance is claimed.

## Binary samples with exact retained data

Take N=462, A=(1,1,−1), B=(−1,1,1,1,1,−1,1), and C=(1,−1,−1,−1,−1,−1,−1,−1,1,−1,1). A row with signed word B has signed period 42: first make the 21 samples B_j A_r in index 3j+r, then append the sign-reversed 21 samples. Its occupied sites are the positive entries. Repeat that period eleven times on the catalog j/N, 0<=j<N. Row C analogously uses a signed period 66 and repeats it seven times on the **displaced** catalog (j+1/2)/N. Put a common-width interval (width d=1/(5N)) at each occupied site across these two catalogs. Intervals are pairwise disjoint; there are 462 in either composite. The two samples V_A, V_B differ only by replacing B with its block-order reversal; they share exactly the same C row. Both have phase fraction 1/5.

Before decoration, use the two rows as one binary catalog on Z/924. At every integer frequency k the raw first-row sum is supported on multiples of 11 and the second on multiples of 7 (the latter includes the catalog translation phase). Any common mode is a multiple of 77. Reversing B preserves the first-row magnitude because its local transform at odd indices is twice the product of the A polynomial evaluated at z and the B polynomial at z³, with z=e^(-2 pi i k/462). At common odd modes, z³=±1, so the value does not change even before taking magnitude; at even local modes only DC mod 42 is nonzero, and its value is fixed. Thus the entire diffraction pattern of the combined catalog is unchanged, including overlap frequencies. All supported noncommon indices are odd. Any even supported index must be a multiple of 462, since both rows' local signed words are antiperiodic.

For any zero-sum product of three modes modulo 924, reduction modulo 7 and 11 shows that a type of noncommon index cannot occur only once (its private residue could not cancel). All three indices noncommon is impossible because their parities would be odd. If two are noncommon of the same type, the third is common and even, hence divisible by 462. The two first-row frequencies in such a product, if they are the ones that change, are negatives modulo 462, so their product is unchanged squared magnitude. Both second-row coefficients are fixed anyway. If all indices are common, each coefficient is unchanged. The three-deck thus agrees by finite Fourier inversion. After decoration by identical intervals equality transfers to the genuine all-real-offset three-point phase words: expand an integral into ordered center tuples, translate by its initial center and use equality of the tuple difference counts. Mixed low/high words follow by inclusion–exclusion. No phase retrieval division or positioning approximation is used.

## A second-order gap, not just unequal levels at one quasimomentum

Use x=omega²/(4 pi²) and H=−(2 pi)^−2 d²/dt². The physical equation is H u=x(1+eta V)u, for example acoustic pressure at constant density and variable compressibility, or one invariant polarization of light at normal incidence and constant permeability. With periodic boundary conditions the free eigenspace at x_0=n², n=33, is spanned by frequencies ±n and has complementary separation g=65. Since hat V(66)=0 for both samples, its projected mass matrix is exactly f I, f=1/5. Let P be this projection and Q=I−P. The exact reduced operator near that eigenvalue is
\[
 (x_0-x(1+\eta f))I-\eta^2 x^2\,P V Q\bigl(Q(H-x-\eta xV)Q\bigr)^{-1}Q V P .
\]
Define its second-order coefficient using D_0=−PVQ(Q(H−x_0)Q)^{-1}QVP. Its diagonal entries are equal because the coefficient V is real and the intermediate frequency sum is invariant under m -> −m. Its off-diagonal entry, up to common conjugation, is
\[
 S=\sum_{m\ne\pm n}
 \frac{\widehat V(n-m)\widehat V(n+m)}{n^2-m^2}.
\]
The two eigenvalues of D_0 differ by 2|S|.

For explicit error control let C_0=2 x_0²/g+4 x_0³/g², and restrict x to [x_0/(1+eta),x_0]. The two corresponding periodic eigenvalues lie here by min–max. Since |x−x_0|+eta x<=2 eta x_0<=g/2, the complementary inverse has norm <=2/g and differs from its free value by at most 4 eta x_0/g². Also |x²−x_0²|<=2 eta x_0². The projected operator therefore differs from (x_0−x(1+eta f))I+eta² x_0² D_0 by at most eta³ C_0. For 0<eta<=10^-9 the two disjoint brackets centered at (x_0+eta² x_0² lambda_j(D_0))/(1+eta f), with radius eta³ C_0/(1+eta f), are inside this interval. For the interior assertion one may bound |lambda_j(D_0)|<=1/g, and observe x_0/(1+eta f) has distance at least (eta x_0/6) from each end at these contrasts. Each ordered eigenvalue of the exact 2x2 reduced operator crosses zero in the corresponding bracket by continuity and the Weyl bound. There are exactly two periodic eigenvalues in the original free cluster; the unprojected neighboring eigenvalues remain away by comparison with the original periodic eigenvalues via min–max. Consequently
\[
 \left|(1+\eta f)(x_+-x_-)-2\eta^2 x_0^2 |S|\right|\le2\eta^3 C_0 .
\]

This separation is a real forbidden interval of the infinite one-dimensional periodic medium, not merely two eigenvalues at a chosen momentum. Let Delta(x,eta) be the trace of the period transfer matrix for u,u'. Its determinant is 1 by the Wronskian. There is a Floquet solution with real momentum exactly when |Delta|<=2. At zero contrast, Delta=2 cos(2 pi sqrt(x)) has Delta''(x_0,0)=−2 pi²/x_0<0. For these explicit finite-layer profiles Delta remains strictly concave in a neighborhood containing the entire tiny cluster: a direct estimate is given below. The two periodic eigenvalues are its roots Delta=2; strict concavity implies Delta>2 throughout the open interval between them, proving a stop band, with propagating band immediately on either side by the sign and continuity. The associated physical squared-frequency width is 4 pi² times (x_+−x_-).

### Explicit concavity scope

Take |x−x_0|<=2 eta x_0 and set p=(x−x_0)/x_0+eta x V/x_0. In coordinates (u,u'/(2 pi n)) the transfer equation on length one is Y'=a[J+p K]Y, a=2 pi n, J=((0,1),(-1,0)), K=((0,0),(-1,0)). Relative to the free rotation write Y=e^{a J t}Z. Then Z'=a p(t)e^{-aJt}K e^{aJt}Z. The rotated K has operator norm 1, and the free period rotation is identity at integer n. On the smaller interval used above, ||p||∞<=2 eta, ||p_x||∞<2/x_0, and p is affine in x. The time-ordered integral series for the second derivative is absolutely convergent. Its order-two term differs from the corresponding free term only by replacing p_x=1/x_0 by (1+eta V)/x_0 in each factor, an operator-norm change at most a²(2 eta+eta²)/x_0². The tail of orders r>=3 has operator norm at most (2a/x_0)²(e^{2a eta}−1). Trace errors are at most twice these bounds; compared to 2 pi²/x_0, their ratio is bounded by 4(2 eta+eta²)+16(e^{2a eta}−1)<10^-4 for 0<eta<=10^-9, using a<208. Thus the claimed sign holds on the entire interval [x_0/(1+eta),x_0]. Analyticity locally and strict signs between crossings also give small adjacent allowed neighborhoods, since the two roots are strictly interior.

## Certified numerical separator

The finite-layer coefficients are the center Fourier sums times sin(pi k d)/(pi k), with the continuous limit d at zero. The attached checker uses integer fixed-point Taylor arithmetic and a Machin-formula rational pi interval. It encloses the symmetric 120001-index truncation; excluded resonant modes are never divided by zero. With J=60000 and |m|>J, one has |n±m|>|m|/2, |n²−m²|>3m²/4, and |hat V(k)|<=462/(pi |k|); the sum of both tails is bounded by 32·154²/(9 J³). All trigonometric and rounding errors are bounded explicitly. The resulting strict intervals are
\[
 |S_A|\in(1665,1668)\cdot10^{-9},\qquad |S_B|\in(407,409)\cdot10^{-9}.
\]
Combining with the projected error bound proves that (x_A,+−x_A,−)/(x_B,+−x_B,−)>4 for every eta in the stated positive range. This ratio describes the widths in omega², not the transmission through a slab of specified thickness.

## A useful failed construction, explained

A single unshifted row with the B word followed by its complement is an exact three-deck pair under block reversal, but is **exactly isospectral at every positive contrast** when each block is one of the two fixed layer matrices X,Y. Reversing B within its half and reversing its complement within the other half reverses the whole binary matrix word up to a cyclic start. The trace of any word in two 2x2 matrices of determinant one agrees with the trace of its reversal. In fact the identity holds for all pairs of real or complex 2x2 matrices: for a dense set take the first diagonal with simple spectrum in some basis and the second with nonzero off-diagonals in that basis; simultaneous conjugation by a suitable diagonal matrix then implements transposition on both. Transposition reverses product order and preserves trace; extend the trace polynomial identity by continuity. The second, shifted row above is essential to this construction, not a superfluous repetition of a local three-deck argument.

The wider context is standard [homometry](https://arxiv.org/abs/0808.0094) and [three-deck inversion on finite groups](https://arxiv.org/abs/math/0603415); the new ingredient of this draft is the certified finite-contrast stop-band separation after exact continuum matching, not the originality of the transform identities or of three-deck ambiguity.

Offline verification:
```sh
sha256sum -c SHA256SUMS
python3 check.py | cmp - replay.txt
```
