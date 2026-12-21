# Piecewise-constant anisotropy from three finite-electrode internal power fields

Theoretical author-side note, not peer reviewed or measured. This identifies interfaces as well as tensor values for a piecewise-constant planar material under explicit geometric hypotheses. It is an exact full-field inverse problem, not a result for finitely many integrated pixels or unspecified interfaces, and provides no uniform stability near junctions.

## Specimen and information

A disk has ordinary real complete-electrode contacts on known separated arcs, unknown positive bounded scalar contact impedances shared by all drives, insulating gaps, and an outer phase which contains a whole boundary collar. Conductivity is a positive definite symmetric matrix **constant in each cell** of a finite partition, with connected open cells and regular real-analytic interface arcs apart from finitely many junctions. Ignore divisions between identical material values. The outer phase may be anisotropic. The electrode voltage profiles for the first two drives are convex cyclic polygon coordinates (or three consecutive ganged groups); a third vector of electrode voltages is independent of the first two modulo constants. Observe the first-two bulk power matrix \(H\) and the pointwise mixed powers \(H_{13},H_{23}\) throughout the specimen, in registered physical coordinates. These are ideal spatial fields. The third self-power is not needed.

With these data, the material cells, their tensors and the contact functions are identified up to null sets. In the scalar piecewise-constant subclass, the first two drives and their cross field suffice. The result uses the boundary calibration and algebraic normalization of the [smooth three-drive reference](https://github.com/SHIN09-git/microstructure-transport-limits/tree/2631c8adb2bb75381d7143f049955c9b2b40e54c/ct-three-drive-anisotropy-internal-power), and extends the argument by matching traces across the detected interfaces rather than differentiating across conductivity jumps.

## 1. Nondegenerate contact coordinates on each side of every regular arc

The [finite Robin voltage order argument](https://github.com/SHIN09-git/microstructure-transport-limits/tree/e2d7016fdaeb7b26d2b9f666e014bc4d780c3e54/ct-convex-voltage-complete-electrode-coordinates) excludes geometric critical points for any nonconstant scalar combination of the two voltage-coordinate solutions. Its sign-domain part does not require coefficient smoothness within the specimen. In each phase the gradients are therefore independent. We also need **one-sided** independence at every regular analytic interface point, not just density away from interfaces.

Near a regular interface, apply an affine isothermal transform in each constant anisotropic phase to make its coefficient scalar. If \(\gamma(t)\) is a common real-analytic interface parametrization, the two affine images of this parametrized curve have nonzero derivative. Extend each parametrization holomorphically and use its local analytic inverse as a conformal chart. The charts agree in their real parameter along the interface and map the two phases to the two half planes of a common local chart. They are piecewise smooth diffeomorphisms with nonsingular one-sided derivatives. Because the interface parameter is shared, the weak flux transmission condition remains the usual scalar one in this chart.

For one voltage combination there, let \(u^+\) be its upper solution, \(v(x,y)=u^-(x,-y)\) the reflected lower solution for \(y>0\), with scalar values \(\sigma^\pm>0\). The transmission conditions say \(u^+-v\) has zero trace and \(\sigma^+u^++\sigma^-v\) has zero normal derivative on the real interval. Their odd/even harmonic reflections give analytic one-sided expansions across the local line. If one one-sided gradient vanishes, the other does too. The first nonconstant homogeneous harmonic term then has order \(k\ge2\); it has the same tangential Cauchy coefficient on each side, and their normal Cauchy coefficients differ by the positive flux ratio. In polar coordinates these leading terms of order \(k\) have exactly \(2k\) simple zero rays in total, including shared interface zeros only once. The next terms cannot create or remove such sectors; across an interface zero, the one-sided angular slopes have the same nonzero sign. Thus there is a geometric critical point, forbidden by the voltage-order argument. The pair of first-order voltage-coordinate traces is consequently nondegenerate on both sides of every regular interface, including for the original anisotropic coordinates. No claim at a physical multicell junction is needed.

## 2. The data reveal the regular material edges

In each open cell, write \(U=(u_1,u_2)\), \(m=H^{-1}(H_{13},H_{23})^T\), \(C=D_xm\). Wherever \(C\) is nonsingular the normalized tensor is
\[
 \bar A=\frac{A}{\sqrt{\det A}}
       =\frac{C^{-1}H^{-1}C^{-T}}{\sqrt{\det(C^{-1}H^{-1}C^{-T})}}.
\]
This is the trace-free-Hessian identity of the smooth reference: in electrical coordinates \(m\) is the gradient of the third solution, whose Hessian has zero trace against the positive conductivity and is invertible whenever nonzero. Its zero set cannot contain a cell subregion because that would make the third potential affine in the two coordinates there, and hence globally by planar unique continuation, against independent voltages. Thus the constant normalized tensor is determined almost everywhere in each cell, even if some \(C\)'s are singular. In the scalar case \(\bar A=I\) is already known.

At a regular interface let \(t\) be the vector of tangential derivatives of the two solutions and \(q\) their common vector of physical normal fluxes, using the same oriented normal on both sides. They are continuous under transmission and linearly independent by §1. With \(A_{nn}\) the conductivity's normal entry, on each side the power has the exact completed-square form
\[
 H=\frac{\det A}{A_{nn}}\, t t^T+\frac1{A_{nn}}\, q q^T
   =\frac1{\bar A_{nn}}\big(\tau t t^T+\tau^{-1}q q^T\big),
 \qquad \tau=\sqrt{\det A}.
\]
To verify, eliminate the normal derivative vector \(n\) from \(q=A_{nt}t+A_{nn}n\) in the quadratic power form. Consequently if \(A^-\ne A^+\) and the normalized tensors differ, \(\bar A\) jumps; if the normalized tensors agree and \(\tau\) differs, \(H\) jumps because the two independent outer products cannot cancel. Conversely, in a homogeneous cell \(H\) is smooth and \(\bar A\) constant. Hence every true regular material edge is detected by the union of the jumps of those two data fields, modulo the finite junction set. This reasoning also compares two candidate partitions using their common locally smooth data and one-sided approximate traces; there can be no extra regular material edge of one model through an ordinary interior point of the other.

## 3. Calibrate one phase, then propagate the scalar factors

The normalized tensor of the outer constant phase is already identified. Use a known affine isothermal change for that constant normalized tensor, followed by a conformal change from the resulting smooth Jordan specimen to a disk. In the outer phase this makes the conductivity a homogeneous scalar, and transforms the contact weights by known positive arclength factors. The [finite-contact internal-power anchor](https://github.com/SHIN09-git/microstructure-transport-limits/tree/2493e3eb1c0b39f5b4b93024b2aacd8d306a67a6/ct-joint-contact-conductivity-internal-power) uses a collar patch and the exact Robin and gap conditions to fix its scalar value, the contacts and the coordinate fields there. Convert back by the common known transforms. The scalar case can start in the original collar directly.

Suppose one phase has already been calibrated and its coordinate fields are known in the uniqueness comparison. At a regular interface with an adjacent unknown scale \(\tau\), the matching phase supplies \(t,q\) and the data identify \(\bar A\) on the new side. Choose \(w\) perpendicular to \(q\), so \(w\cdot t\ne0\). Then the exact new-side limit gives
\[
 \tau=\frac{\bar A_{nn}\,w^T H w}{(w\cdot t)^2}.
\]
The boundary trace of \(u\) and its physical conormal flux on the interface are already the same from the previous side. Once the new constant \(A\) is found, elliptic Cauchy uniqueness across that regular arc identifies the coordinate fields throughout the connected cell (extend their difference by zero across the arc in the same constant tensor and use interior continuation). Iterate across the adjacency graph. A path avoiding the finitely many junctions crosses only regular arcs, so the material cell graph is connected to the outer phase. This determines all constants and all interfaces.

The jump locator relies on exact locally resolved \(H\) and \(\bar A\); extremely weak jumps, nearly singular mixed derivatives, analytic-arc modeling errors, and near-junction fields can make a practical classifier ill-conditioned. The proof does not claim CAD-quality interface reconstruction from a camera or theorem for arbitrary anisotropic functions with corners everywhere.

Replay: `python3 check.py | cmp - replay.txt` checks the tensor completed-square and normal-projection identities using exact rational inputs, not an electrode or measurement simulation.
