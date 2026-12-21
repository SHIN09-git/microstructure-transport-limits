# Sharp five-position calibration at a flat transmitting interface

Short analytic companion to the [self-calibrated thermal step model](https://github.com/SHIN09-git/microstructure-transport-limits/tree/ce59777b205943ddf2234bf50750df7299a3505b/ct-self-calibrated-thermal-interface-step), author-side checked. In its exact perfectly transmitting two-half-space model, at one known time and with finite registered sample distances on either side, **five** samples suffice. Every fixed four-position design can miss even the relative electrical generalized-eigenvalue contrast, not merely an inconvenient thermal parameter. This is an ideal two-material step result, not a sampling guarantee for a real image. The lower bound concerns fixed scalar locations with complete local power matrices, not all adaptive thermal sensing.

## Five suffice, rather than six

At the fixed time, write the side's temperature matrix as
\(Y(x)=T_*+(T-T_*)F_\lambda(x)\), \(F_\lambda(x)=\operatorname{erf}(x\sqrt{\lambda})\) and \(\lambda=(4\alpha t)^{-1}\). The three-distance method from the first side gives its initial matrix, its diffusivity and the common interface matrix \(T_*\). For the second side, use only two finite distances \(0<x_1<x_2\). Then
\[
 \frac{\|Y(x_1)-T_*\|_F}{\|Y(x_2)-T_*\|_F}
 =\frac{\int_0^{x_1}e^{-\lambda r^2}dr}{\int_0^{x_2}e^{-\lambda r^2}dr}.
\]
This ratio is strictly increasing in \(\lambda\): its logarithmic derivative is the larger-interval weighted mean of \(r^2\) minus the smaller-interval weighted mean. The nonzero step assumption makes the differences nonzero. The ratio identifies that side's diffusivity; back-substitution then gives the second initial matrix. The same effusivity-ratio, capacity-ratio and electrical-spectral formulas apply. Absolute joint thermal/electrical scale remains unidentifiable.

## Four fixed positions can fail even for the spectral contrast

A design with three on one side and only one on the other leaves the other diffusivity free: after determining \(T_*\), vary \(\lambda\) and set \(T-T_*=(Y(x)-T_*)/F_\lambda(x)\). The electrical contrast can vary with this free parameter. With a direct interface-temperature sample the other three positions still leave at least one side with at most one sample. Consider the remaining balanced case of two positive finite distances per side, allowing the two chosen pairs to be different.

Use diagonal positive temperature matrices with a **common constant second entry** on both sides and distinct positive first entries \(T_-,T_+\). All observed matrices then carry only the first-coordinate thermal step information. For each side keep its two observed first entries fixed. As the common first-coordinate interface temperature \(T_*\) varies near its true interior value between \(T_-,T_+\), solve for \(\lambda\) and \(A=T-T_*\) using that side's two samples. This is a smooth local solution: its Jacobian determinant (up to nonzero factor \(A\)) is
\(D=F_1F'_2-F_2F'_1<0\),
where \(F_i=F_\lambda(x_i)\), prime differentiates \(\lambda\). The sign follows by differentiating \(F_\lambda(x)=2\sqrt{\lambda}\,\pi^{-1/2}\int_0^x e^{-\lambda r^2}dr\); its logarithmic derivative decreases with the interval endpoint. The inferred initial value \(T\) has derivative
\[
 \frac{dT}{dT_*}=1+\frac{F'_1-F'_2}{D}
 =\frac{(1-F_2)F'_1-(1-F_1)F'_2}{D}>0.
\]
For the last inequality the ratio \((1-F_\lambda(x))/\partial_\lambda F_\lambda(x)\) strictly decreases in \(x\); with \(z=x\sqrt\lambda\) it is \((2\lambda/z)\int_0^\infty e^{-v^2-2zv}dv\). These positive derivatives depend on the two distances and their base diffusivity, **not** on the two initial values. Choose the base \(T_->0\) sufficiently small compared with \(T_+\) while keeping a strictly interior \(T_*\), and then make a small actual variation of \(T_*\). The derivative of \(\log(T_+/T_-)\) is nonzero. The resulting continuum keeps all four samples fixed. The effusivity ratio adjusts to keep the shared \(T_*\), and stays positive for small changes.

With the common second entry \(L>0\), the electrical generalized eigenvalue ratio is the ratio of \(T_+/T_-\) and \(L/L=1\), because the common multiplicative capacity ratio affects both eigenvalues equally. It therefore changes among these indistinguishable four readings. These diagonal positive electrical matrices are admissible in the local model: with tangential and flux vectors chosen as coordinate axes, any diagonal positive pair is obtained from the flat-tensor transmission formula by taking \(\tau=\sqrt{H_{11}/H_{22}}\) and \(\bar A_{nn}=1/\sqrt{H_{11}H_{22}}\) on each side, then extending the piecewise affine electrical solutions. This validates the lower bound as a local interface ambiguity, not just one for arbitrary temperature arrays.

## Finite unknown thermal resistance: four Laplace moments if the two initial matrices are known

In the distinct finite-resistance protocol of the preceding note, assume the two initial matrices \(T_\pm\) are read, so that \(\|\Delta T\|_F>0\) is known. Three positive rates on one side determine \(\beta,C_+,d_+\) from its curvature, slope and offset. The shared contact identity is
\[
 C_-=\beta\,\|\Delta T\|_F-C_+ .
\]
Thus a single Laplace magnitude on the other side fixes \(d_-\) from its now-known offset and curvature factor. The remaining ratios follow as before. This uses full time traces to form the moments or their calibrated equivalents, not four instantaneous image pixels. It does not claim optimality of four moments for every sensing model or stability at zero temperature contrast.

Replay: `python3 check.py | cmp - replay.txt` verifies the ratio and shared-amplitude algebra on illustrative fixtures; the lower bound and ratio monotonicity are analytical.
