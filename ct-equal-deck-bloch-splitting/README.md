# Equal diffraction or equal three-point statistics do not fix square-corner wave splitting

Research draft, author-side checked. Two explicit periodic binary-layer pairs have identical all-frequency diffraction intensity. One also matches the complete oriented three-point phase law. Nevertheless, their four-mode scalar optical or acoustic spectra differ at the corner of the Brillouin zone, already at first order in contrast. In the larger-effect, two-point-only example, the first **local** squared-frequency gap differs by a factor greater than 160 at every positive contrast up to 10^-5. Both gaps go to zero with contrast. These are local, lossless wave results, not a complete band gap, an instrument test, vector Maxwell in arbitrary media, or a priority claim.

## Exact continuum problem

On the two-dimensional unit torus, put c=1+eta V where V is the indicator of congruent, disjoint squares. Consider
\[
 A_k u=\omega^2(1+\eta V)u,\qquad A_k=(-i\nabla+k)^2 ,
 \quad k=(\pi,\pi).
\]
This is the scalar out-of-plane electric-field equation for z-invariant dielectric media with constant magnetic permeability, or an acoustic pressure equation at constant mass density and variable positive compressibility. We use units in which the background wave speed is 1. At the corner the bottom eigenvalue of A is L=2 pi² with four modes indexed by (0,0),(0,1),(1,0),(1,1) after negating their Fourier integer labels; the next is 5L. There is no assumption on homogenization or on approximate Fourier truncation.

Write T=A^{-1/2}(1+eta V)A^{-1/2}; its four largest eigenvalues mu_j are 1/omega_j² (ordered decreasing). Set a=1/L, P for the four-mode projection and C=P V P. If lambda_j(C) are ordered decreasing, then for 0<eta<2/5,
\[
 |\mu_j/a-(1+\eta\lambda_j(C))|
 \ \le {\eta^2\over 4/5-2\eta}
 \quad(1\le j\le4).
\]
Indeed the complementary block norm is at most a/5+eta a, the cross block norm at most eta a, and each top eigenvalue is at least a−eta a by min–max. At each level s in this cluster the complementary block minus s is strictly negative. Completing the square yields the four-dimensional inertia comparison with positive Schur correction bounded by a eta²/(4/5−2 eta). Comparing the ordered crossings to those of PTP gives the estimate, including multiplicities. This argument controls all excluded harmonics. The matrix C has entries V_hat(m_i−m_j), up to common transpose/conjugation, which has no effect on its spectrum.

## 1. Matched two-point pair and a strictly large local splitting ratio

In (Z/4)² take U={(0,0),(3,1),(2,0)} and W={(0,0),(2,1),(2,2)}. The nine centers of either U+W or U−W are distinct; divide coordinates by four and translate identical axis-aligned squares of side 1/8 to the resulting centers. Each square has area 1/64. The center spectrum is U_hat W_hat or U_hat conjugate(W_hat), so the mask magnitudes coincide for every continuum lattice mode after multiplication by the common square form factor. Consequently the binary two-point phase law agrees for every real offset. The checker independently enumerates the ordered difference counts.

Let q=sin(pi/8)/(pi/8). The four-mode matrix is M/64. Its diagonal is 9 and a lattice Fourier difference (h,l) in this matrix has common square form factor q^{|h|+|l|}. The centered traces tr (M−9 I)^3 are −72 q^4 and +120 q^4. More specifically, the centered characteristic polynomials, factored into two quadratics (signs matched throughout), are
\[
 p_A(t)=\prod_{s=\pm1}\big[(t+s q)^2-(5q^4+s\,6q^3+5q^2)\big],\qquad
 p_B(t)=\prod_{s=\pm1}\big[(t-s q)^2-(5q^4+s\,10q^3+5q^2)\big].
\]
A direct 4x4 determinant using the finite Fourier sums gives these identities; the checker records their exact algebra and verifies rational root brackets. The first two centered eigenvalues of A are in (2.898,2.901) and (2.873,2.875), whereas B has exactly one positive centered eigenvalue and it is greater than 5. (All four roots are real by Hermiticity.)

Thus at 0<eta<=10^-5 the normalized inverse-eigenvalue gap in A is less than eta(0.028/64+E), and in B greater than eta(5/64−E), where E=2 eta/(4/5−2 eta). The ratio of squared-frequency gaps multiplies this lower ratio by (mu_A,1 mu_A,2)/(mu_B,1 mu_B,2). Since 0≤V≤1 and eta is positive all these mu's lie in [a,(1+eta)a], so the ratio of squared-frequency gaps (B/A) exceeds 160. The A gap is positive by its lower root separation and the same error bound. This does not give the ratio at a larger contrast. Tracking k away from the corner is not necessary for this local claim; in particular no global frequency interval of excluded propagation is inferred.

## 2. An exact whole three-point match still misses a four-cycle in the corner matrix

Set A=(1,1,−1), B=(1,1,1,1,−1,1,1) and B'=reverse(B). In Z/42 the initial 21 signed samples are the block word s(3j+r)=B_j A_r, then s(t+21)=−s(t). The second medium uses B' in place of B, and the occupied set has f=(1+s)/2. At integer frequency 0 both counts are 21; all nonzero even modes vanish. At each odd mode the signed Fourier polynomial is twice a product of the A polynomial in z and the B polynomial in z³, where z=e^(−2 pi i k/42). Reversing B conjugates on the unit circle up to a unit factor, so every Fourier magnitude is unchanged. In a zero-sum product of three discrete frequencies (modulo 42), three odd frequencies cannot sum to zero. Accordingly the bispectra either vanish or reduce to common power at the third (DC) frequency. The complete oriented deck through three follows by finite Fourier inversion; the checker also compares all 42² offset pairs independently.

Embed the sites by j -> (2j,j)/42 modulo the unit torus, and decorate them with identical squares of side 1/84. The squares are disjoint because their y coordinates differ by at least 1/42. To verify the full continuous three-point claim, expand the integrated product of indicators into ordered tuples of centers and translate by the first center in each summand. Each term now depends only on the center differences, the continuous offsets and the common shape. The finite deck equality supplies equal multiplicities for every tuple of center differences. Binary mixed words then agree by expanding each low-phase indicator as 1−V. There is no approximation in moving from discrete sites to arbitrary real shifts.

Let F_j be the occupied-set Fourier sum at discrete frequency j and let q=sin(pi/84)/(pi/84). After removing the equal diagonal and dividing by the square area, the four-mode matrices have diagonal zero and off-diagonal blocks W,W*, where
\[
 W=\begin{pmatrix}qF_{-1}&q^2F_{-3}\\q^2F_{1}&qF_{-1}\end{pmatrix}.
\]
Indeed the x-only difference uses the vanishing frequency 2, while a y or diagonal step uses frequency 1 or 3 with a possible minus sign. Their ordered centered eigenvalues are the two singular values of W and their negatives, all real. Both matrices have the same squared Frobenius norm of W, but
\[
 |\det W|^2
 =q^4|F_1|^4 +q^8 |F_3F_1|^2
  -2q^6 \Re(F_{-1}^3 F_3).
\]
The last real part differs. In the embedding x=e^(−2 pi i/42), the reduction of the difference modulo Phi_42 is the nonzero degree-11 polynomial with increasing coefficients
\[
(144,\ 720,\ -288,\ -720,\ -288,\ 576,\ 1152,\ -432,\ -1584,\ -144,\ 720,\ 432).
\]
The checker does this in Z[x], without floating point roots (it forms the real parts using each conjugate and division by two). Irreducibility of Phi_42 proves unequal values. Equal trace of W W* and unequal determinant imply that the difference between its two ordered singular values is unequal as well: its square is tr(W W*)−2|det W|. The Schur estimate proves that the first two local squared-frequency gaps differ for every sufficiently small positive eta, with a nonzero linear contrast coefficient.

## Interpretation and scope

A two-mode crossing detects only the magnitude of one Fourier coefficient at first order. At a simple unperturbed mode, the first-order shift uses the mean, and the second-order shift contains only squared Fourier magnitudes (apply quadratic self-adjoint perturbation theory to T). The square corner is different: interference around closed walks of three or four plane-wave modes probes products of three or four Fourier amplitudes. Complete three-point data supply the triangular products but not in general the four-cycle. This supplies a clean necessary qualifier to an intensity-only argument, not a verdict about the quality of diffraction-based empirical prediction.

The geometry uses standard homometry and triple-deck degeneracy, not a claim to invent either. See [Grimm and Baake, Homometric point sets and inverse problems](https://arxiv.org/abs/0808.0094) and [Keleti and Kolountzakis, triple correlations in finite cyclic groups](https://arxiv.org/abs/math/0603415). The four-mode viewpoint is standard in periodic media; compare the distinct physical configuration and purpose of [Sakai, Miyai and Noda, two-dimensional coupled-wave theory](https://doi.org/10.1364/OE.15.003981). The result here is the combination of exact binary continuum deck matching, an explicit local corner counterexample and (for the first pair) a non-asymptotic certified gap ratio. Literature positioning is preliminary, with no priority or journal-rank claim.

Offline verification:
```sh
sha256sum -c SHA256SUMS
python3 check.py | cmp - replay.txt
```
