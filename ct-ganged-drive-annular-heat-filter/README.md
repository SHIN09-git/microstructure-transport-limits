# Two ganged voltage drives and a multiscale heat readout identify the dangerous corner mode

Theoretical, author-side checked. In the registered planar checkerboard model of the [sharp electrode-count theorem](https://github.com/SHIN09-git/microstructure-transport-limits/tree/4f33e4ccede01f82e8734d194945b9423cf71a0c/ct-sharp-corner-mode-electrode-count), the operator may know the junction center, phase contrast, outer checkerboard scale and a certified upper radius of the rounded core, without knowing the material outside the junction. Two fixed **group voltage patterns** suffice to excite and steer its leading singular mode. A logarithmic list of concentric annular bulk-power reads recovers its rank-one mode matrix with super-algebraically small deterministic mode-contamination. This is a conditional positive measurement strategy in an ideal model, not a device test, inverse reconstruction of the entire material, or a lower bound on what instruments need.

Use fixed real CEM contacts in a unit disk with a homogeneous boundary collar. As in the cited theorem, the exterior may vary arbitrarily within a common symmetric ellipticity range away from the known checkerboard ball and collar. Normalize the fixed outer checkerboard length to order one. Let \(a>0\) be a certified core radius lying beyond the rounding, with exact straight four-sector coefficients throughout \(a<r<b_0\) for a fixed \(b_0>0\). The core itself may be an arbitrary source-free uniformly elliptic material inside \(a\) for the modal readout; smooth scaled templates are needed only if interpreting that mode as a finite peak rate at the innermost rounding. All constants below may depend on the fixed contrast, groups and outer scale.

## 1. Three consecutive electrode groups, two drive coordinates

Partition all electrode arcs into at least three nonempty groups, each contiguous in the cyclic ordering (gaps and consecutive pads are permitted). Impose one common voltage on the electrodes of each group. In the singular adjoint pairing the individual boundary coefficients are now summed into their group integrals. If every group integral were zero, each of the disjoint group intervals on the outer boundary would contain both signs of the singular adjoint, since even a single entire electrode cannot have identically zero trace. The [crosscut and sign-sector proof](https://github.com/SHIN09-git/microstructure-transport-limits/tree/4f33e4ccede01f82e8734d194945b9423cf71a0c/ct-sharp-corner-mode-electrode-count) works on these group intervals verbatim. With three groups, two independent group voltage coordinates (modulo a common constant) therefore control both first angular coefficients. The compactness argument gives uniform rank over the exterior class as before. More generally \(2q+1\) consecutive groups control the first \(2q\) coefficients even if there are many more physical pads. A fixed total-current protocol for electrically ganged pads is equivalent via the positive group voltage-to-current matrix; it does not separately fix the current on every individual pad. No individual ideal current drive has been identified with a fixed group voltage.

Contiguity is substantive. If three groups are instead three diametrically paired pad sets, with half-turn-symmetric contacts and exterior, their group voltages are even under the half-turn. The first two checkerboard modes are both odd under it, so all such drives miss both coefficients. The positive claim is for the consecutive arrangement.

Choose two fixed basis drives in the three-group voltage space, normalized in its Euclidean quotient norm. Let \(A=(A_1^{(1)},A_1^{(2)})^T\) represent the leading **growing** coefficient for the two drives. For \(a\) sufficiently small, \(\|A\|\) is bounded below uniformly by the sharp-corner theorem and energy closeness between the actual and ideal sharp core solutions. This holds even for rough/anisotropic cores with the same uniform ellipticity, because the change in the sharp solution's core energy is \(O(a^{2\gamma})\).

## 2. Annular power separates growing and reflected modal powers exactly

Write \(\lambda>0\) for the distinct angular exponents and group together a repeated eigenspace. Let \(A_\lambda,B_\lambda\) be the matrices of growing and decaying mode coefficients for the two drives, with energy-normalized angular basis; in products below modes are summed to give a matrix on drive coordinates. For the annulus \((s,2s)\), exactly inside the checkerboard sector region, its bulk Joule power pairing is
\[
 P(s)=\sum_{\lambda>0}\lambda\big[(2^{2\lambda}-1)s^{2\lambda} A_\lambda^TA_\lambda+
                  (1-2^{-2\lambda})s^{-2\lambda}B_\lambda^TB_\lambda\big].
\]
Angular orthogonality separates modes, and the growing/decaying cross terms cancel between radial and angular gradients, including in polarization. No logarithmic radial mode is present because the enclosed region has zero total flux. Thus
\[
 {P(s)\over c_\gamma s^{2\gamma}}
  = AA^T+\sum_{\lambda>\gamma}C_\lambda s^{2(\lambda-\gamma)}
             +\sum_{\lambda\ge\gamma}D_\lambda s^{-2(\lambda+\gamma)},\qquad
 c_\gamma=\gamma(2^{2\gamma}-1),
\]
where \(C_\lambda,D_\lambda\) are positive semidefinite and unknown.

For clarity, the bounds on these infinite tails do not require assuming modal coefficients independent. At \(a\), use incident/reflected traces \(p_\lambda=A_\lambda a^\lambda\), \(q_\lambda=B_\lambda a^{-\lambda}\). Core passivity yields \(\|q\|_\Lambda\le\|p\|_\Lambda\) in the weighted modal trace norm, uniformly in the outside and in unit drive; a fixed outer trace \(h_b\) within the sector region gives \(p=D h_b-D^2q\), \(D_\lambda=(a/b)^\lambda\). Hence \(\|q\|_\Lambda\lesssim a^\gamma\) and the growing coefficients have uniformly bounded weighted trace at \(b\). After any spectral cutoff \(\lambda_+\) in the growing tail, its normalized contribution at \(2s<b\) is bounded by
\(C s^{-2\gamma}(2s/b)^{2\lambda_+}\).
After a cutoff \(\lambda_-\) in the decaying tail at \(s>a\), its contribution is bounded by
\(C(a/s)^{2(\lambda_-+\gamma)}\).
These operator-norm bounds follow first on each unit real drive, and then uniformly on the two-coordinate symmetric matrices.

## 3. A filter whose read weights stay bounded as the order grows

Fix a dyadic scale ratio \(b_d=2\). Select the first \(m\) distinct nonconstant positive powers \(\mu=2(\lambda-\gamma)>0\) and the first \(m\) negative powers \(\nu=-2(\lambda+\gamma)<0\) in §2. Form the degree-\(2m\) polynomial
\[
 W(z)=\prod_{\mu}\frac{z-b_d^\mu}{1-b_d^\mu}
            \prod_{\nu}\frac{z-b_d^\nu}{1-b_d^\nu}=\sum_{j=0}^{2m} w_j z^j.
\]
At the scales \(s_j=s_0 b_d^j\), take the signed combination with weights \(w_j\) of the **already normalized** power matrices. The \(AA^T\) term survives since \(W(1)=1\), and all the listed powers cancel exactly. Repeated angular exponents at \(2,4,\ldots\) need only one root each. Because all the roots \(z_*>0\), the weight amplification is exactly
\[
 \|w\|_1=\prod_{z_*}\frac{1+z_*}{|1-z_*|}.
\]
For fixed \(K>1\), the exponents grow linearly with mode index, so the large positive roots and small negative roots contribute a summable logarithmic tail. The finite first factors are fixed (notably large if an exponent approaches zero). In particular \(\|w\|_1\le C_K\) **uniformly in the number of annuli**, for fixed \(K\) and the dyadic ratio. This is not a contrast-uniform bound. The filter is signed and does not preserve Loewner order; we use the stated operator-norm remainder bounds.

For any \(h\ge a\) sufficiently small, choose \(s_0=h^{3/4}\) and
\(m=\lfloor \log(1/h)/(4\log 2)\rfloor\). Then every annulus lies on a scale between \(h^{3/4}\) and \(h^{1/4}\), and its outer edge is inside \(b\) for small \(h\). The omitted spectral cutoff indices grow linearly in \(m\). Applying the two tail bounds yields
\[
 \|\widehat M-AA^T\|_\mathrm{op}
 \le C \exp[-c\log^2(1/h)]+C\delta\,h^{-3\gamma/2}
\]
when each scalar unnormalized power read has deterministic absolute error at most \(\delta\). To see the first term, for small \(h\), \(2s/b\le h^{1/8}\) and \(a/s\le h^{1/4}\); combine \(m\gtrsim\log(1/h)\) with the spectral cutoffs, and absorb the fixed normalization power of \(h\). To see the second, the polarization has a fixed finite error factor and the innermost \(s^{-2\gamma}\) is \(h^{-3\gamma/2}\). The constants are uniform over the exterior. A fixed non-small \(h\) may simply be treated with the few-annulus bound instead of this asymptotic.

In particular, if the true core is smaller than \(\exp[-C_0\sqrt{\log(1/\delta)}]\), choose that value for \(h\), with \(C_0\) large enough for the deterministic term. Only \(O(\sqrt{\log(1/\delta)})\) annuli are needed and the error is bounded by \(\delta\exp[O(\sqrt{\log(1/\delta)})]\). If the core is larger, \(h=a\) is allowed and the explicit bias term applies. No optimality against all possible protocols is claimed. The procedure never sends annular widths below the certified non-sector core.

## 4. From three scalar readings per annulus to a drive

With two group coordinates, use the heat from each individual basis drive and their normalized sum to polarize each annulus. The diagonal entries are first two energies, and the off-diagonal is the sum-drive energy minus their half sum. The leading eigenvector of \(\widehat M\) (global sign arbitrary) is then the best singular-mode drive up to an angle \(O(\eta/\|A\|^2)\) when its matrix error \(\eta\ll\|A\|^2\), by the ordinary rank-one eigengap estimate. The known uniform lower bound on \(\|A\|\) is what makes this stable in the restricted geometry. The two diagonal readings alone suffice to choose a drive of asymptotic strength at least \(1/\sqrt2\) of best among unit linear combinations, but cannot recover a general relative sign. The sign ambiguity example concerns the abstract rank-one matrix, not a universal lower bound using these physical specimens.

If the readout is a known linear bulk temperature model rather than instantaneous power, with common thermal coefficients and no contact heat, use the temperature difference of two circular masks after a short exposure as the annular reading. At diffusion time \(t\ll s^2/\kappa\), its error for a fixed unit drive is bounded by
\[
 C s^{2\gamma}\frac{\sqrt{\kappa t}}{s}+C e^{-c s^2/(\kappa t)}.
\]
Indeed the heated weight is the smoothed annulus indicator. Its near-annulus \(L^1\) discrepancy is \(O(s\sqrt{\kappa t})\) by the Gaussian heat kernel and boundary collar measure. The local power density there is \(O(s^{2\gamma-2})\) by the sector trace bound and interior transmission regularity. Away from the annulus, use the off-diagonal exponential bound on the weight error and the total power bound. A finite pulse is handled by averaging over its exposure times with the largest diffusion time in the displayed estimate. This does not calibrate an actual thermometer, thermal diffusivity or out-of-plane heat loss.

This positive result uses a registered outer sector annulus and an adaptive scale choice based on its certified inner-core bound. It does not contradict the [fixed regional counterexamples](https://github.com/SHIN09-git/microstructure-transport-limits/tree/1adc71fa33b76435abc166ddc1c524b5977648b8/ct-identical-registered-junction-peak), in which the finitely many fixed read regions are not guaranteed to resolve such known annulus scales. Exact thermal matching of arbitrary unregistered pixel arrays and finite instrument performance remain different questions.

Replay: `python3 check.py | cmp - replay.txt`. The check verifies exact rational root cancellation and read-weight norms for a particular exponent list, plus one polarization arithmetic example; not a numerical PDE or sensor simulation.
