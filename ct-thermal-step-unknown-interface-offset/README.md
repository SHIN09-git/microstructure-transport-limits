# Six ideal thermal points also locate an unknown flat interface offset

Author-side theoretical addendum to the [known-offset sharp sample count](https://github.com/SHIN09-git/microstructure-transport-limits/tree/0ec08d6727ea623a49acecd1f625e85a6a6e00ec/ct-thermal-interface-sharp-sample-count). The unknown position of a flat, perfectly transmitting interface can be inferred rather than supplied **if its normal direction is known**. At a single known time, four points on a known one side and two on the other determine the offset, two diffusivities, relative capacity and the two electrical spectral fingerprints of the ideal step model. This concerns an exact local two-half-space step, not segmentation of a real thermogram or a general solution for curved interfaces.

## One side: three interval masses determine a Gaussian's center and width

Let the signed normal coordinate of the unknown interface be \(\xi\); use four known finite points \(x_1<x_2<x_3<x_4<\xi\). As before the temperature matrices in an ideal step lie on one affine line and, on this side, have the form
\[
 Y(x)=T_*+A\operatorname{erf}((\xi-x)\sqrt\lambda),
 \qquad A=T_- - T_*,\quad \lambda=(4\alpha_-t)^{-1}>0 .
\]
Assume \(A\ne0\) (equivalently a nonzero initial temperature step). The norms of successive matrix differences supply three interval masses proportional to
\[
 J_i(\lambda,\mu)=\int_{x_i}^{x_{i+1}}\exp(-\lambda x^2+\mu x)\,dx,\qquad
 \mu=2\lambda\xi .
\]
The common unknown scale includes the step amplitude, Gaussian normalization, and \(\exp(-\lambda\xi^2)\). Suppose two parameter pairs produce the same ratios of the three masses. Scale one exponential to make the integrals of their difference zero on each of the three disjoint intervals. Unless the densities agree identically, the difference must have an interior zero in each interval. Its zeros satisfy equality of the two logarithms, a polynomial of degree at most two. Three distinct zeros are impossible. Therefore the two parameters and the ordinary contact offset \(\xi=\mu/(2\lambda)\) are uniquely determined. This argument never uses approximate clamping of the far-side temperature.

The local ratio inverse is nonsingular. For any interval the gradient of \(\log J_i\) is \((-{\mathbb E}_i x^2,{\mathbb E}_i x)\) with expectation under the normalized exponential on that interval. For adjacent intervals \(i,j\), the slope
\[
 \frac{{\mathbb E}_j x^2-{\mathbb E}_i x^2}{{\mathbb E}_j x-{\mathbb E}_i x}
\]
is a positive-weighted mean of \(x+y\) for \(x\) from interval \(i\), \(y\) from interval \(j\), with weights \(y-x>0\). The slopes for interval-pairs \(1,2\) and \(2,3\) lie on strictly opposite sides of \(x_2+x_3\), since this is the largest possible sum for the former and the smallest possible sum for the latter. Thus the two log-ratio gradients are independent. On compact parameters and prescribed separated sampling positions away from vanishing step amplitude, the inverse is locally Lipschitz, with constants not uniform as these restrictions are removed.

With \(\lambda,\xi\) known, the first-side intercept \(T_*\) and its initial matrix are determined by two points. The [known-offset procedure](https://github.com/SHIN09-git/microstructure-transport-limits/tree/0ec08d6727ea623a49acecd1f625e85a6a6e00ec/ct-thermal-interface-sharp-sample-count) uses two opposite-side points relative to that offset and the common \(T_*\) to recover the other thermal diffusivity and initial matrix. Relative thermal capacities and the two electrical spectral contrasts then follow, retaining the same common scale ambiguity. This six-sample argument does not claim a general lower bound for all adaptive or multiple-time protocols.

## Optional planar orientation recovery

If the normal direction is not given, choose two distinct **parallel** probing lines transverse to the unknown straight interface and four first-side points on each. The same single-line calculation recovers the respective intersection parameters, because the perpendicular distance to a flat interface is a nonzero common projection times signed distance along each line. The two intersection points determine the interface line and their side labels fix the orientation. Its known projection factor then converts the line-coordinate width to physical diffusivity. Add two opposite-side points on either line to finish as above. This is a ten-position sufficient protocol in the exact flat step model, not an optimal count; it degenerates for tangent probe lines or one vanishing temperature step. The distant geometry and uncertain positions of a real thermal contact are not included.

Replay: `python3 check.py | cmp - replay.txt`. This checks the interval separation algebra and illustrative Gaussian masses. Uniqueness is the two-root argument, not numerical fitting.
