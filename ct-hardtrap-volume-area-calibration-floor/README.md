# A linear hard-trap calibration floor even with exact volume and interface area

Research draft, author-side checked. The [unknown-position hard-trap lower bound](../ct-hardtrap-position-jitter-floor/README.md) is not just a missing-volume effect. Even if the material's fluid volume and total interface area are supplied **exactly**, a bounded unknown calibration distortion can hide a change of order sigma in mean survival. The proposed ambiguities use smooth cavities and a globally smooth, orientation- and volume-preserving change of coordinates with displacement and derivative both O(sigma). This concerns unknown non-rigid calibration, not a known probabilistic blur, pure translation or any actual stage measured here.

## 1. Explicit same-volume and same-area cavities

The hard-trap medium is a fluid ellipsoid Omega surrounded by absorbing solid in a unit torus, lying inside a fixed small ball. Choose semi-axes a_i=R exp(x_i), i=1,2,3 with sum x_i=0. Its volume is fixed. Put A(x)=area/(4 pi R²) and S(x)=sum exp(−2x_i). The exact mean lifetime for a torus-uniform start is
\[
 \tau(x)=\frac{|\Omega|R^2}{5D_0\, S(x)} .
\]
Indeed the Dirichlet Poisson solution in the fluid is (1−sum y_i²/a_i²)/(2D_0 sum a_i^-2), and its uniform fluid average contributes the factor 2/5 of the central value. A pore-uniform initial distribution divides the answer by the same volume.

The normalized area of a volume-preserving stretched sphere is the surface average
\[
 A(x)=\mathbb{E}_{\omega\in S^2}\sqrt{\sum_i e^{-2x_i}\omega_i^2}.
\]
Both functions are analytic near the sphere. On the plane sum x_i=0 their expansions are
\[
 A=1+\tfrac{4}{15}p_2-\tfrac{8}{63}p_3+O(|x|^4),
 \qquad S=3+2p_2-\tfrac43p_3+O(|x|^4),
 \qquad p_j=\sum_i x_i^j.
\]
For example, expand the square root in t=sum (e^{-2x_i}−1)omega_i² and use the exact spherical moments E∏ omega_i^{2k_i}=∏(2k_i−1)!!/(2 sum k_i+1)!!. The checker reproduces the rational reductions. On the chart x=(u,v,−u−v), at (u,v)=(t,0) the Jacobian determinant of (A,S) is (128/105)t³+O(t⁴), since the corresponding determinant for (p_2,p_3) is −12t³. Thus at fixed small t!=0, the constant-area level curve in this two-dimensional shape family has a direction along which S changes at nonzero first order.

Follow this analytic curve for a small parameter eta. Two cavities then have exactly the same volume and interface area, but their mean lifetimes differ by c eta+O(eta²), c nonzero. They have uniform smoothness and rolling-radius bounds over this fixed small family. Their shape change is small about a fixed strictly nonspherical base, not a claim of a first-order lifetime change for volume-preserving deformations of a ball.

## 2. All phase queries can be identical

The exact diagonal map from the base ellipsoid axes to the second axes has determinant one. Realize it inside the common small cavity region by a global volume-preserving calibration deformation of the torus. Indeed if L is the traceless diagonal logarithm of the axis-ratio matrix, W(y)=L y has divergence zero. It admits vector potential −(y cross W(y))/3, since W has degree one and its divergence is zero. Multiply that vector potential by a fixed smooth cutoff equal to one on the region containing the entire small ellipsoid path, and take its curl. Its time-one flow agrees with exp(L) on that cavity, is smoothly extended by the identity outside a neighborhood, and has sup displacement and C¹ error bounded by C|eta|. The flow has unit Jacobian everywhere. It maps the two complements, hence their solid labels, exactly.

In the first data configuration the actual probe position is its intended location. In the second it is the image under this unobserved global flow. If |eta| is a sufficiently small constant multiple of sigma, these both obey the bounded-error model and produce the same answer at every intended coordinate. Their volume and interface area side data are also the same. Any adaptive procedure, even with unbounded noiseless probes, therefore has identical transcript under the two configurations but mean lifetimes separated by order sigma. Fresh independent identical flip noise preserves the indistinguishability. This floor is compatible with the earlier O(sigma) bias guarantee and rules out using volume and area alone to calibrate an unknown volume-preserving warp. A rigid translation or pure rigid rotation of the entire measurement model would not prove such a floor.

The exact checker verifies the shape transversality calculation. No measured stage calibration or particular pore sample was used.

    sha256sum -c SHA256SUMS
    python3 check.py | cmp - replay.txt
