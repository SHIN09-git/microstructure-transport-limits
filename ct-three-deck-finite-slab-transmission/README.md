# Finite slabs with equal three-point data can have near-opposite transmission

Research draft, author-side checked. Take the [contrast-two exact-three-point layered pair](../ct-three-deck-contrast-two-stopband/README.md) and repeat each unit period into a finite slab between identical uniform half-spaces of phase 1. Over the whole normalized frequency interval x∈[906.48,906.52], slab A at **100 or more periods** transmits less than 5·10^-7 of incident power, while slab B transmits greater than 0.8 at **every** positive integer number of periods. The statement is at normal incidence in a uniform, lossless scalar wave equation. The interval is narrow, not robust to arbitrary contrast changes, and this does not concern a fabricated filter or induced heating.

The same inequalities hold if the two unit-cell phase indicators are independently changed by sets of volume at most 10^-8 within its representative period, provided each changed template is then repeated exactly. This deliberately small, normalized symmetric-difference envelope is not a manufacturing tolerance. Exact three-point equality is only the nominal statement; the altered specimens can differ by at most 2m·10^-8 for any offset word of length m≤3. We do not allow arbitrary unrelated cell-to-cell variation in the finite slab.

## 1. Uniform certified single-period data

Write x=omega²/(4 pi²), exterior wave number a=2 pi sqrt(x), and use coordinates (u,u'/a). For each x let M_i be the real unimodular transfer through one period. The first solid left edge may differ between the two nominal cells. A fixed common cell origin at the first *potential* left edge lies in the free phase or on its edge, so changing to that origin only conjugates by a free rotation. The trace and all exterior-coordinate Frobenius norms used below are unchanged. Equivalently one may arrange the two prescribed slab origins at their first solid edge; the perturbed cell retains its nominal slab cut.

The checker uses the same exact polynomial interval arithmetic and Dyson remainder from the linked finite-contrast proof. Instead of solving for roots, it uniformly validates entries on the frequency interval. Specifically
\[
 \operatorname{tr}M_A>2.00667,\quad
 1.99059<\operatorname{tr}M_B<1.99154.
\]
For B the exterior-coordinate off-diagonal absolute values are less than .092 and .113, and the absolute difference of diagonal entries divided by two is less than .030. The checker validates Taylor intervals throughout the interval, not merely several points. The Taylor series center is the rational 907.35; the coefficient generator is the same as the parent method. Rescaling from reference derivative denominator 60 pi to exterior derivative denominator a has condition number less than 1.004 in this interval.

## 2. Small independent unit-cell changes

Along a nominal cell the prefix transfer in exterior coordinates has operator norm less than 3.35, uniformly in the whole frequency interval. At the Taylor center the earlier interval-prefix Frobenius bound plus the in-layer estimate gives <=5/3 in the reference coordinates; varying x adds at most exp(.7·.87)<2 by the interaction-picture solution; the exterior change of coordinates adds less than 1.004. A unimodular 2x2 matrix and its inverse have equal operator norms. For a perturbed cell, variation of constants relative to the nominal unit-cell prefix gives
\[
 \|\widetilde M_i-M_i\|
 \le 3.35\,[\exp(191(3.35)^2\,\delta)-1] < 8\cdot10^{-5},
 \qquad \delta=\int |V_i-\widetilde V_i|\le10^{-8}.
\]
Here exterior normalization gives generator difference of norm a |V_i−Vtilde_i| (contrast increment is exactly one), and a<191. Hence even with the allowed changes A has trace above 2.00650. B still has trace between 1.99040 and 1.99170, off-diagonal bounds .093,.114, and half-diagonal difference bound .031. The same proof can use the common external slab cut since free rotations preserve these norms. For the statistical discrepancy, telescope each product of m phase indicator factors for each specimen against its own nominal template, and integrate. Word differences obey the stated 2mδ bound after triangle inequality.

## 3. Actual power scattering through the finite sample

With identical lossless exterior media, conversion to forward/backward waves gives the power transmittance of any real unit-determinant transfer Q as
\[
 \mathcal T(Q)={4\over \|Q\|_F^2+2}.
\]
For example, the squared modulus of its traveling-wave denominator (before the common factor 2) is (Q_11+Q_22)^2+(Q_12−Q_21)^2=||Q||_F²+2 det Q. Both exterior group velocities are the same so power is the squared transmission amplitude.

The A matrix has expanding eigenvalue exceeding exp(.08) since its trace is greater than 2 cosh(.08). Thus ||M_A^N||_F²≥rho(M_A)^{2N}>exp(.16 N), giving T_A<5·10^-7 for N≥100. For B let cos theta=tr(M_B)/2, J=M_B−cos theta I. Cayley–Hamilton yields
\[
 M_B^N = \cos(N\theta) I+{\sin(N\theta)\over\sin\theta} J .
\]
The Frobenius cross term is zero since tr J=0. The validated entries imply
\[
 \frac{\|J\|_F^2}{\sin^2\theta}
 \le\frac{2(.031)^2+(.093)^2+(.114)^2}{1-(1.99170/2)^2}
 < 3 .
\]
Therefore ||M_B^N||_F²<3 and T_B>.8 for every N, including at the same finite sizes as A. This is a power contrast certificate, not merely a registry of Bloch eigenvalues in an infinite model. All perturbation and frequency claims above remain one-dimensional and at normal incidence.

    sha256sum -c SHA256SUMS
    python3 check.py | cmp - replay.txt
