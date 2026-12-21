# A certified contrast-two stop-band separation after exact three-point matching

Research draft, author-side checked. For the binary, periodic samples of the [exact-three-point layered construction](../ct-three-deck-normal-incidence-stopband/README.md), the contrast no longer has to be infinitesimal: at fixed phase ratio 2 the two **normal-incidence** squared-frequency stop-band widths near x=907.35 differ by more than 4.05. Here x=omega²/(4 pi²) in the same unit-cell model. They have the same exact oriented phase words through length three, all ordinary diffraction intensities, and phase fraction 1/5. This is a specific finite fixed contrast, not a guarantee across a contrast interval, a complete gap over arbitrary angles, material measurements or engineering tolerance. The frequency intervals are normalized model values.

## Transfer matrix and exact claim

The free-coordinate vector is (u,u'/(60 pi)). In a layer of length ell and phase compressibility (or dielectric coefficient) c=1 or 2, its evolution generator is
\[
 60\pi\begin{pmatrix}0&1\\-c x/900&0\end{pmatrix}.
\]
Let F(x) be the product of all layers over a unit period and Delta(x)=tr F(x). The Wronskian gives det F=1. A real Bloch momentum exists exactly when |Delta|≤2. The checker certifies the strict signs of Delta−2:
\[
\begin{array}{c|cccc}
 A &906.2358\ (-)&906.2362\ (+)&908.4703\ (+)&908.4708\ (-)\\
 B &907.0770\ (-)&907.0775\ (+)&907.6272\ (+)&907.6278\ (-).
\end{array}
\]
It also certifies Delta''<−1/100 for each specimen throughout |x−907.35|≤1.2. Thus there is one root in each of the indicated disjoint end brackets; the whole interval between them has Delta>2 and is a true normal-incidence stop band, with allowed intervals next to it. In particular the width is greater than 2.2341 for A and less than 0.5508 for B, so their ratio is greater than 4.05. Multiplying by the common 4 pi² converts both widths into squared angular frequency without changing the ratio. We do not identify these gaps by following a band label from zero contrast through all intermediate values.

## What is rigorously enclosed

The relative center is the rational x_0=907.35. Let t=x−x_0 and a=60 pi. For a constant layer let u=(2 pi ell)^2 c (x_0+t), C(u)=cos sqrt(u), and S(u)=sin sqrt(u)/sqrt(u) defined at 0 by continuity. The exact transfer matrix is
\[
 \begin{pmatrix}
 C(u) & a\ell S(u)\\
 -a\ell(c/900)(x_0+t)S(u)&C(u)
 \end{pmatrix}.
\]
The checker builds every degree-14 Taylor coefficient about t=0 with outward-rounded integer interval endpoints. Pi uses alternating Machin bounds. Both analytic scalar functions are expanded with their factorial series. In each coefficient, if the terms after scalar index 90 are omitted, their absolute sum is at most 2·8^91/182! (the code checks |u_0|, |u_1|<4, uses binomial coefficients bounded by 2^j, and compares successive terms). The code adds an explicit outward scalar remainder. Truncated polynomial multiplication of the layer factors is exact at the retained orders modulo these validated interval bounds; discarded higher coefficients cannot feed back into the retained degrees.

For the period-level remainder a separate estimate avoids multiplying large interval boxes over a frequency interval. Given the reference fundamental matrix F_0(y) at x_0 and spatial position y, the exact perturbed transfer is F_0(y) Z_t(y), where Z_t'=t F_0^{-1} B'_c F_0 Z_t and B'_c is the derivative of the displayed generator with respect to x. The code verifies the Frobenius norm of every prefix at layer ends is at most 77/50. Inside one layer the evolution norm is bounded by exp(1/23)≤23/22: this follows from the norm of the symmetric part of its generator, with the displayed exponent verified layer by layer. Thus sup||F_0(y)||≤G=5/3; the inverse has the same operator norm since its determinant is 1. Since the high phase has fraction 1/5, the integrated perturbation norm is at most
\[
 L=7/10>G^2\,(\pi/15)(1+1/5).
\]
The time-ordered series now bounds the absolute trace coefficient of order j by 2G L^j/j!. The checker encloses the value and second derivative remainders beyond order 14 using this bound on |t|≤6/5. It checks the second derivative via the constant coefficient plus absolute bounds on every nonconstant term. All endpoint signs and gap width comparisons use rational intervals; exploratory transfer scans are not needed for replay.

The same two finite binary samples and all-offset equality proof are inherited exactly from the linked construction; neither medium is numerically resampled at this stage. The intervals support a finite-contrast mathematical counterexample to identifying the stop-band width from those correlations, but not new claims about measured multilayers or reconstruction data in general.

    sha256sum -c SHA256SUMS
    python3 check.py | cmp - replay.txt
