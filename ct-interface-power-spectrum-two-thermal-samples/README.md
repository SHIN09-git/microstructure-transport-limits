# A two-drive spectral fingerprint for anisotropic interfaces, including short thermal blur

Theoretical author-side companion to the [piecewise-anisotropic identification theorem](https://github.com/SHIN09-git/microstructure-transport-limits/tree/9454aae805702494f0f8d4db0213cdac999c0c2a/ct-piecewise-anisotropy-mixed-power-interfaces). At a regular registered two-phase interface, the **two** local Joule-power fields and their cross field give two interface contrast fingerprints that do not depend on the unknown electric field amplitudes. One can recover them from a pair of knowingly mixed, thermally blurred samples without a logarithmic distance penalty. This does not recover a full anisotropic tensor from two drives, resolve unknown many-phase junctions, or certify thermography hardware.

## Precisely what two power matrices tell us

Use the true one-sided \(2\times2\) bulk power matrices \(H_-,H_+\) in the same two drive coordinates. Assume the tangential derivative vector \(t\) and common oriented flux vector \(q\) of the two electrical solutions are independent along the regular interface. The [convex finite-electrode voltages](https://github.com/SHIN09-git/microstructure-transport-limits/tree/e2d7016fdaeb7b26d2b9f666e014bc4d780c3e54/ct-convex-voltage-complete-electrode-coordinates) and analytical interface hypotheses of the piecewise theorem guarantee this, but the local calculation only needs the independence.

Write \(\tau_\pm=\sqrt{\det A_\pm}\) and \(\bar A_\pm=A_\pm/\tau_\pm\). The physical interface normal is \(n\). Transmission and a completed square give
\[
 H_\pm={1\over n^T\bar A_\pm n}\,[t\ q]\,
       \operatorname{diag}(\tau_\pm,\tau_\pm^{-1})\,[t\ q]^T.
\]
Therefore the two generalized eigenvalues of \(H_+\) relative to \(H_-\), unordered, are
\[
 \lambda_\pm=
 \frac{n^T\bar A_-n}{n^T\bar A_+n}
 \left\{\frac{\tau_+}{\tau_-},\frac{\tau_-}{\tau_+}\right\}.
\]
In particular the observable
\(\tfrac12|\log(\lambda_1/\lambda_2)|\) is the **magnitude** of the log conductivity-scale jump, and
\(\tfrac12\log(\lambda_1\lambda_2)\) is the log ratio of the normalized normal entries. The unordered ratio does not tell which material has the larger \(\tau\) without identifying the tangential vs flux mode. A whole ordered-field prior, or a calibrated tangential mode, can supply that label separately. It is not encoded by the positivity of the orientation alone. If the same normalized anisotropy holds on both sides, the geometric mean is one; in particular for two scalar phases this directly gives the unordered ratio of conductivities. A single drive can miss a scalar jump entirely when its tangential and flux contributions cancel (e.g. \(H_-=I,\ H_+=\mathrm{diag}(\rho,\rho^{-1})\) and drive coordinates proportional to \((1,\sqrt\rho)\)).

The power traces are identical if and only if **both** \(\det A\) and the physical normal entry \(A_{nn}\) are identical across the interface. This is a genuine blind direction for these traces: along a horizontal interface the tensors \(\begin{pmatrix}1+b^2&b\\b&1\end{pmatrix}\) have the same determinant and normal entry for arbitrary shear parameter \(b\), though the tensor changes. It is not a claim that their entire interior/corner response is always coincident.

If \(\lambda_{\min}(H_\pm)\ge m>0\) and the two estimated traces have spectral-norm error \(\le e<m\), the relative error bound
\((1-e/m)H_\pm\preceq \widehat H_\pm\preceq(1+e/m)H_\pm\)
and generalized Rayleigh min-max bound each log-eigenvalue change by
\(\log[(1+e/m)/(1-e/m)]\).
The same bound applies to each of the two scalar fingerprints, even at a repeated eigenvalue. This does not require identifying individual eigenvectors near coincidence.

## A blur-aware two-sample design

Let the interface near a registered point \(p\) be \(C^{1,1}\), with its known tangent and a fixed local curvature bound \(L\). The rest of the interfaces and the specimen boundary (if present) lie a fixed positive distance from \(p\); the matrix field is bounded globally and \(C^\beta\) on each local side up to the interface, \(0<\beta\le1\). An ideal common, known constant heat diffusivity \(\kappa\) and linear instantaneous deposition give the image of the power matrix convolved with the Gaussian at known diffusion length \(\ell=\sqrt{\kappa t}\) (or the interior short-time homogeneous heat semigroup). Take one matrix sample at each center \(p\pm b\ell n\), \(b>0\) fixed. These samples **deliberately mix** the two sides. For the exact tangent half-planes the same-side mass is \(p_b=\Phi(b/\sqrt2)>1/2\), where \(\Phi\) is the normal distribution function.

The actual two sampled matrices obey
\[
 Y_+=p_bH_++(1-p_b)H_-+E_+,\qquad
 Y_-=(1-p_b)H_++p_bH_-+E_-
\]
with \(\|E_\pm\|\le C(\ell^\beta+L\ell)+\delta\) for sufficiently small \(\ell\), using local trace matrices at \(p\) and per-sample matrix error \(\delta\). The Gaussian's expected Hölder variation is \(O(\ell^\beta)\). The mismatch between the actual sides and the tangent half-planes is constrained by a normal width \(L|x_\parallel|^2\). Integrate the conditional normal Gaussian density (bounded by \(C/\ell\)) against that width and the tangential Gaussian moment \(O(\ell^2)\); the mass error is \(O(L\ell)\). The remaining distant mass, including the influence of a distant boundary under homogeneous fixed thermal data, is exponentially small. If the two centers and normal are only approximately located, an additional \(O(\zeta/\ell+|\Delta n|)\) term follows for a position misregistration \(\zeta\) and small normal error in the same fixed neighborhood; without such control the sign-side inference can fail.

Invert the displayed \(2\times2\) mixing matrix; its row absolute-sum amplification is \(1/(2p_b-1)\). This gives both trace matrices at \(p\) with error
\(O((\ell^\beta+L\ell+\delta)/(2p_b-1))\), and the spectral invariants with the preceding \(1/m\) conditioning. With fixed \(b\), there is **no extra \(|\log\ell|\)** from moving the sample centers far away to eliminate thermal mixing. At \(b=0\) both samples coincide and the reconstruction is impossible by this scheme; very small nonzero \(b\) amplifies noise. This is a conditional local inversion of known mixing, not deconvolution of arbitrary unregistered images. It does not claim minimax optimality against protocols using a complete observed thermal field or the actual resolution of a sensor.

Replay: `python3 check.py | cmp - replay.txt`. The files verify the exact generalized eigenvalue and mixture inversion algebra on rational fixtures. The geometric and heat-kernel error estimates are theoretical.
