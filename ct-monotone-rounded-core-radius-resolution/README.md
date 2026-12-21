# Annular heat reads resolve the radius of a monotone rounded checkerboard core at the sharp noise exponent

Theoretical author-side result, not peer reviewed or measured. It complements the [known-core annular readout](https://github.com/SHIN09-git/microstructure-transport-limits/tree/5c816448477a08dcc7349646b6f955d697b851e1/ct-ganged-drive-annular-heat-filter). With a registered planar checkerboard junction and a known upper bound on its rounding radius, two sliding annular scales suffice for a constant-factor estimate of that radius down to order \(\delta^{1/(2\gamma)}\), where \(\delta\) is a calibrated **absolute** error per unnormalized bulk-power reading and \(\gamma=(4/\pi)\arctan(K^{-1/2})\). The exponent is optimal for any adaptive radial weighted-power/terminal protocol in this bounded-noise model. It does not describe unregistered survey images, arbitrary nonradial measurements, or fresh random repeats.

## Model

As in the earlier note, fix a known centre, outer checkerboard ball, contrast \(K>1\), a common homogeneous boundary collar, separated real CEM contacts, and a common uniform ellipticity class for the exterior. Use two fixed normalized group voltage drives with three consecutive groups, so that the sum of their leading growing mode powers is uniformly positive for small core radius. The two phases outside the core are exactly those of the known sharp four-sector model throughout the junction ball. Model power means \(\int_{\rm annulus}\sigma|\nabla u|^2\) on the whole annulus. It can be approximated by calibrated short heat reads as in the earlier theorem; any thermal approximation error must be included in \(\delta\). This note does not assign \(\delta\) to a physical thermometer.

The unknown core radius \(a\) satisfies \(0<a\le h_0\) with \(h_0\) sufficiently small. Inside that disk the rounded material is obtained **by removal of high material only**, so \(\sigma_{\rm core}\le\sigma_{\rm sharp}\) pointwise. It has replaced all the high phase by low phase on \(r<\eta a\) for one known fixed \(\eta>0\), and it agrees with the checkerboard for \(r>a\). This last condition and the first fixed inner fraction make \(a\) physically comparable to the size of the rounded removal, instead of an arbitrary oversized bound. The core shape may otherwise be unknown or smooth. Lengths and the error statement are in normalized fixed outer-scale units. For the lower bound we can use a fixed self-similar rounded template within this class.

## 1. The reflected lowest mode cannot disappear under monotone removal

At radius \(a\), write \(p_\lambda=A_\lambda a^\lambda\) and \(q_\lambda=B_\lambda a^{-\lambda}\) for incoming/growing and reflected/decaying angular coefficients of one drive, and \(\Lambda=(\lambda)\) in the angular \(\sigma\)-weighted basis. Work on traces modulo constants. Normalize the core Dirichlet-to-Neumann map \(T\) to the unit interface circle, including the same angular weights (equivalently use its trace-pairing quadratic form). The sharp sector core has map \(\Lambda\). The reflection is
\[
  \sqrt{\Lambda}\,q=R\sqrt{\Lambda}\,p,\qquad
  R=(I+S)^{-1}(I-S),\quad S=\Lambda^{-1/2}T\Lambda^{-1/2}.
\]
This follows from matching \(\Lambda(p-q)=T(p+q)\). It does not assume the core preserves angular modes. Quadratic-form monotonicity gives \(K^{-1}I\le S\le I\), so \(0\le R\le[(K-1)/(K+1)]I\).

The diagonal \(r_1=\langle e_1,Re_1\rangle\) for the lowest mode has the uniform bounds
\[
 \frac{1-K^{-1}}4\,\eta^{2\gamma}\ \le\ r_1\ \le\ \frac{K-1}{K+1}.
\]
For the lower bound, \(R\ge(I-S)/2\). On the lowest angular trace test the sharp field \(r^\gamma\phi_1\) inside the rounded core's energy; removing the prescribed fraction lowers energy by at least \((1-K^{-1})\gamma\eta^{2\gamma}/2\). Indeed the sharp first-mode energy density has the same angular weight in high and low sectors: amplitudes of the matched cosine and sine pieces differ by \(\sqrt K\), offsetting the conductivity factor. Thus half the sharp energy out to any radius is in the high sectors. Divide this energy loss by \(2\gamma\) to obtain the stated reflection lower bound. This uses only removal in the known inner fraction, not detailed circularity of the actual new interface.

Core passivity and the fixed outer trace give \(\|p_{\lambda>\gamma}\|_\Lambda=O(a^{2-\gamma})\) (project \(p=D h_b-D^2q\) onto those modes, where \(D_\lambda=(a/b)^\lambda\) and \(\|q\|_\Lambda\le\|p\|_\Lambda=O(a^\gamma)\)). Hence for each drive
\[
 B_1=r_1a^{2\gamma} A_1+O(a^{2}).
\]
In particular the squared amplitudes added over the two fixed drives, denoted \(B^2=\sum_j B_{1,j}^2\), satisfy
\(m_1 a^{4\gamma}\le B^2\le m_2 a^{4\gamma}\)
with fixed \(m_1>0\), \(m_2<\infty\), uniformly for small \(a\). For a known self-similar core \(r_1\) itself is a fixed computable number from a dimensionless Dirichlet problem. Without monotone removal, the scalar reflection can vanish: a fully low core gives positive diagonal, a fully high core gives negative diagonal by strict reverse energy comparison, and interpolating through a growing high disk in an otherwise low core gives a continuous binary family with a zero diagonal in between. This contrast example does not invoke smooth interfaces or a radius inferred from a zero reflection.

## 2. Two annuli and safe radius refinement

Add the unpolarized energies for the two drives and set
\(Y(s)=P(s)/[\gamma(2^{2\gamma}-1)s^{2\gamma}]\).
Its two leading terms are \(A^2+c B^2s^{-4\gamma}\), with \(c=2^{-2\gamma}\). For a currently certified upper bound \(a\le h\), take \(s=C_0h\) with a sufficiently large fixed \(C_0\), and measure \(Y(s)\) and \(Y(2s)\), i.e. the annuli \((s,2s)\) and \((2s,4s)\). The starting bound \(h_0\) ensures their outer edge lies entirely in the known sector region. Set
\[
 \widehat B^2=\frac{s^{4\gamma}(Y(s)-Y(2s))}{c(1-2^{-4\gamma})}.
\]
The growing lowest mode cancels independently of the unknown exterior. The next growing exponent \(2-\gamma\) contributes \(O(s^4)\) after this rescaling, and the remaining decay contributes at most \(C a^{4\gamma}(a/s)^{4-4\gamma}\), by the modal trace-energy bound. Raw per-read error \(\delta\) gives an \(O(\delta s^{2\gamma})\) term. Therefore \(C_0\) can be fixed so that
\[
 |\widehat B^2-B^2|\le \varepsilon_0 a^{4\gamma}+C_1(h^4+\delta h^{2\gamma}),\qquad 0<\varepsilon_0<m_1/4 .
\]
The constants can be chosen from the fixed setup estimates; the existence result does not provide a sensor-calibrated numerical bound. The possibly signed estimator is not assumed nonnegative.

Let \(g(h)=C_1(h^4+\delta h^{2\gamma})\). A valid radius interval is
\[
 \left[
 \Big({(\widehat B^2-g(h))_+\over m_2+\varepsilon_0}\Big)^{1/(4\gamma)},
 \min\!\left\{h,\Big({(\widehat B^2+g(h))_+\over m_1-\varepsilon_0}\Big)^{1/(4\gamma)}\right\}
 \right].
\]
If \(\widehat B^2\ge2g(h)>0\), its endpoints determine a constant factor, uniform in \(a\) and the specimen. Otherwise update \(h\) to the upper endpoint; this is bounded by \(C\max(h^{1/\gamma},\, \delta^{1/(4\gamma)}h^{1/2})\). For a small fixed starting bound, it is at most half of \(h\) whenever \(h\) is still above a sufficiently large constant times \(\delta^{1/(2\gamma)}\), unless it already gives a two-sided interval. Thus at sufficiently low absolute error the protocol either certifies a radius to a constant factor or certifies it lies below the noise resolution scale. Every annulus lies beyond the **previous certified** upper core radius, never an unverified estimate of it.

With a fully known self-similar core one may also obtain relative consistency when \(\delta/a^{2\gamma}\to0\) and \(a\to0\): use any initial constant-factor estimate, then let the multiplicative annular offset \(C_0\) grow sufficiently slowly to make the higher reflected tail \(o(a^{4\gamma})\) and the noise \(o(a^{4\gamma})\), still with \((C_0 a)^4=o(a^{4\gamma})\). Estimate \(A^2=\sum_j A_{1,j}^2\) from the paired growing combination \((Y(2s)-2^{-4\gamma}Y(s))/(1-2^{-4\gamma})\); its error tends to zero. Substitute the known \(r_1\) into the leading relation \(B^2/A^2=r_1^2 a^{4\gamma}(1+o(1))\). Without the template the constants, not exact radius, are determined by the reflection interval.

## 3. Matching bounded-noise lower exponent, even with adaptive radial reads

Compare two members with the same fixed exterior and contact geometry and with inner radii \(a\) and \(a/4\) in a fixed admissible rounded template. It suffices to bound each one's measurement distance to the same sharp-core specimen. At a fixed circle \(b\) in the sector ball, the effective reflection is \(D R D\) with \(D_\lambda=(a/b)^\lambda\). Its norm in the angular trace energy is \(O(a^{2\gamma})\) for any passive core. Thus the sharp vs rounded interior DtN operators at \(b\) differ by \(O(a^{2\gamma})\) in the trace-to-dual norm, by the stable Cayley transform. The exterior CEM variational solve with this circular DtN then changes its energy norm, electrode potentials for fixed currents (or currents for fixed electrode voltages), and the growing trace at \(b\) by \(O(a^{2\gamma})\), uniformly for unit-norm drives.

For all bounded radial weights supported inside \(b\), the Joule read difference is also \(O(a^{2\gamma})\): in \(a<r<b\) the growing/decaying cross energies cancel after angular integration. The integrated difference of the growing energies is bounded by the product of the \(O(a^{2\gamma})\) growing-trace difference and the two uniformly bounded growing-trace norms at \(b\). The reflected energy integrates to at most \(\|q\|_\Lambda^2=O(a^{2\gamma})\) from \(a\) outward. Within \(a\) each specimen individually has total energy \(O(a^{2\gamma})\) (by the corresponding trace and passivity), which bounds its contribution even when the radial weight varies arbitrarily. This estimate is uniform in the radial query and includes annular polarization if its drives are normalized.

Accordingly every normalized permitted reading can differ by at most \(C a^{2\gamma}\) between the two radii. If the bounded error \(\delta\) exceeds a constant multiple of \(a^{2\gamma}\), a common midpoint transcript is feasible for the two specimens, adaptively for any query choice and even for repeated reads. Thus there is no radius-\(a\) versus radius-\(a/4\) guarantee below this order using the stated radial/terminal observation class. This lower bound assumes adversarial bounded errors, not repeated independent noise averaging. It does not extend to nonradial fine-scale probes, unnormalized high-power excitations, or pointwise interior observations.

Replay: `python3 check.py | cmp - replay.txt`. The finite arithmetic verifies the two-term cancellation, one reflection inequality family and the noise scaling; the estimate and lower bound are analytical. No temperature or conductivity measurement has been performed.
