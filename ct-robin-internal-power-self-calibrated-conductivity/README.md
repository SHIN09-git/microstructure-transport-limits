# Two internal Joule fields and their cross term self-calibrate scalar conductivity at finite Robin electrodes

Theoretical, author-side checked, not independently reviewed. This complements planar power-density inversion, not a replacement for it. With two fixed convex voltage profiles on a true finite complete-electrode specimen, an interior power-density matrix measured on a connected region that meets a homogeneous boundary collar determines the scalar conductivity there **without separately prescribing its value or a field direction at one interior point**. The collar's conductivity is unknown. The contact impedances are known, positive and constant on each contact; there is a genuine insulating gap. No terminal current readings are needed for the stated anchor. We obtain a conditional Hölder stability estimate, using physics in the collar and no inversion from boundary data alone.

## Model and data

Use the unit disk with separated fixed positive-length electrode arcs and at least one open insulating gap. Conductivities are positive isotropic scalars bounded above and below, and constant (an *unknown* value in that same compact range) on a fixed connected collar of the rim. The observed interior region \(X\) is relatively compact in the disk, simply connected, with controlled inner path length; it meets the collar in a patch containing a fixed open ball. On \(X\) assume enough local regularity for the pointwise differentiations below, for example uniformly \(C^{1,\alpha}\) conductivity. Away from these regions the conductivities may be rough but uniformly elliptic. Use the same two fixed actual **electrode voltage** profiles \(U_i^{(1)},U_i^{(2)}\) corresponding to a strictly convex vertex polygon in cyclic electrode order or to a triangle on three consecutive ganged groups. The [finite-contact coordinate result](https://github.com/SHIN09-git/microstructure-transport-limits/tree/e2d7016fdaeb7b26d2b9f666e014bc4d780c3e54/ct-convex-voltage-complete-electrode-coordinates) supplies positive orientation and independence of the electrical fields on \(X\); its local sign argument is sufficient. Standard data are the three independent entries of the matrix
\[
 H_{ij}=\sigma\,\nabla u_i\cdot\nabla u_j,\qquad i,j=1,2,
\]
in the given physical coordinates on \(X\). Three polarized local bulk power observations give these three fields; exposure integration, finite pixels and noise calibration are not being identified with them. For the stability estimate take a common positive lower eigenvalue of \(H\) on \(X\) and a common \(W^{1,\infty}(X)\) bound. No positive determinant is required up to the specimen boundary: on insulating gaps the fields are both tangent.

For two specimens \(\sigma,\tilde\sigma\) in the stated class, there exist \(C<\infty\) and \(\beta>0\), depending on the fixed geometry, bounds, collar and conditioning, with
\[
 \|\log\sigma-\log\tilde\sigma\|_{L^\infty(X)}
 \le C\|H-\widetilde H\|_{W^{1,\infty}(X)}^{\,\beta}
\]
for sufficiently small data discrepancy. Exact equality of \(H\) implies equality of the conductivity on \(X\) and the collar, not in arbitrary unobserved interior regions. The exponent and constants are conditional, not numerical noise recommendations. All assumptions about the collar and the ordered electrode voltages are independent of the recovered data.

## 1. Planar frame equations, leaving only a constant angle

Write \(S_i=\sqrt{\sigma}\nabla u_i\), \(f=\tfrac12\log\sigma\) and use the positive orientation of \(S_1,S_2\). Put
\[
 a=\sqrt{H_{11}},\quad b=H_{12}/a,\quad c=\sqrt{H_{22}-b^2},
 \qquad
 S_1=a e,\quad S_2=b e+c n,\ n=Je,
\]
where \(J\) denotes positive quarter-turn and \(e=(\cos\theta,\sin\theta)\). The known determinant lower bound gives \(a,c>0\) uniformly. Then \(\div S_i=-\nabla f\cdot S_i\) and \(\curl S_i=J\nabla f\cdot S_i\), with \(\curl v=\partial_xv_y-\partial_yv_x\). Direct substitution gives
\[
 2\nabla\theta=\frac ac \nabla(b/a)-J\nabla\log(ac),\qquad
 e\cdot\nabla f=-n\cdot\nabla\theta-e\cdot\nabla\log a,\quad
 n\cdot\nabla f=n\cdot\nabla\log a-e\cdot\nabla\theta .
\]
For example the divergence and curl equations of \(S_1\) immediately give the second and third relations; eliminating their \(\nabla f\) terms from the corresponding pair for \(S_2\) gives the first. This is the standard two-dimensional frame step of [Bal–Bonnetier–Monard–Triki](https://doi.org/10.3934/ipi.2013.7.353), in these Cholesky coordinates. We do not claim their frame formula as new. They anchor an initial orientation and conductivity value; the goal here is to supply both from finite Robin/gap conditions.

Let \(\varepsilon=\|H-\widetilde H\|_{W^{1,\infty}(X)}\). The observed coefficients and the angle gradients differ by \(O(\varepsilon)\). Lift both angles on simply connected \(X\) and integrate along the bounded inner paths. The scaled frames satisfy
\[
 \widetilde S_i=R_\varphi S_i+O(\varepsilon)\quad \text{in }X
\]
for a single angle \(\varphi\) up to the indicated error. It is not valid to choose this constant angle separately per drive.

## 2. Propagate the rotation discrepancy through the collar

On the common collar let \(s=\sqrt{\sigma_{\rm col}/\widetilde\sigma_{\rm col}}>0\). There all \(u_i,\tilde u_i\) are harmonic. On the measured collar patch the unscaled gradients therefore satisfy
\(\nabla\tilde u_i-sR_\varphi\nabla u_i=O(\varepsilon)\).
Regard this as the holomorphic difference \(\tilde g_i-s e^{-i\varphi}g_i\), with \(g_i=u_{i,x}-iu_{i,y}\).

This holomorphic difference extends, with a common bound, to fixed small neighborhoods of interior subarcs of any chosen electrode and any chosen gap. Here is the local Robin verification, since a generic reflection of the potential across an electrode would be incorrect. Use a local conformal logarithmic coordinate \(z=e^w\), \(w=x+iy\), in which the rim arc is \(x=0\). After subtracting the constant drive voltage on that electrode, let \(h(w)\) be a harmonic primitive of the resulting real potential, and choose its imaginary constant at an interior point. At the boundary its Robin relation is
\(\operatorname{Re}(h'(w)+\kappa h(w))=0\) with constant \(\kappa=(z_i\sigma_{\rm col})^{-1}\). Reflect the holomorphic function \(h'+\kappa h\) across the straightened arc by Schwarz reflection, then solve the scalar analytic ODE on the doubled local strip to extend \(h\). Uniform local harmonic/Robin estimates away from endpoints, the uniform voltage maximum principle, and the compact range of \(\kappa\) control the extension on a smaller strip. On the gap use \(\kappa=0\); this is ordinary harmonic Neumann reflection. The logarithmic coordinate derivative is a bounded nonzero holomorphic factor on these patches. Both specimens extend even when their \(\kappa\)'s differ, so their indicated holomorphic difference extends too.

Use a fixed finite chain of overlapping complex disks from the observed collar patch through the interior of the collar and into the gap and contact subarc neighborhoods. The three-circle inequality propagates the smallness of that **difference**:
\[
 |\nabla\tilde u_i-sR_\varphi\nabla u_i|\le C\varepsilon^\beta
\]
on the selected compact subarcs and connecting paths, for some fixed \(\beta>0\). No continuation through a contact endpoint, geometric re-registration, or lower bound on \(\det H\) along these paths is required. This continuation can have a small exponent.

## 3. The gap and the fixed electrode voltages remove all ambiguities

Use any one of the nonconstant drives. Its tangential derivative cannot vanish identically on a fixed insulating subarc: it would give both constant value and zero flux there, hence a constant harmonic collar solution, and by planar unique continuation a constant bulk solution, incompatible with the prescribed nonconstant voltages. Similarly the bulk potential cannot be constant on the fixed interior subarc of any chosen electrode. If it were, constant conductivity and contact impedance would give constant normal derivative there; harmonic Cauchy uniqueness on the circular collar would make it of the form \(d_0+d_1\log|z|\) throughout that collar. A gap then gives \(d_1=0\), the same contradiction. These nonzero variations admit uniform lower bounds on the two chosen subarcs under the stated priors. Otherwise take a subsequence using \(H\)-compactness of the uniformly elliptic exterior and a convergent subsequence of the scalar collar values. The CEM limit has the same prescribed nonconstant voltages and homogeneous collar; the local uniform regularity away from ends passes the vanishing variation to that limit. Planar unique continuation applies also to the possible measurable symmetric limit.

On the gap, both measured field directions are tangent. At a point of nonzero tangential derivative the comparison's normal projection yields \(|\sin\varphi|\le C\varepsilon^\beta\). Thus the rotation is near \(+I\) or \(-I\). Write \(\rho=+s\) or \(-s\) for the corresponding scalar. Integrate the gradient comparison along the fixed collar paths to obtain **one** additive constant \(d\) for the selected drive:
\(\tilde u=\rho u+d+O(\varepsilon^\beta)\) on the chosen subarcs, together with the analogous normal gradient comparison there. On an electrode with applied voltage \(U_i\), compare the two Robin laws:
\[
 U_i=(\rho-\rho/s^2)u+d+(\rho/s^2)U_i+O(\varepsilon^\beta).
\]
Subtract this at two points of the **same** electrode providing the nonzero potential variation. It follows that \(|s-1|\le C\varepsilon^\beta\), using the compact positive range of \(s\). Next use two separate electrode subarcs with different prescribed voltages for that drive. Subtract the displayed identity across them. The near-negative choice \(\rho/s^2\approx-1\) would give a fixed nonzero discrepancy, so \(\rho\) is near positive unity, and \(R_\varphi\) is near \(I\). This step does not suppose the bulk potential equals the applied electrode voltage; the Robin drop is essential for fixing scale without measured currents.

Finally the frame comparison on \(X\), now anchored, gives \(\|\nabla(f-\tilde f)\|_\infty\le C\varepsilon^\beta\) via the two gradient-component identities. The collar anchor value has already been determined to the same precision by \(s\). Integrating on \(X\) proves the asserted bound. If terminal currents are independently available, one may instead calibrate the scale from their contour flux difference through edges of a pair of gaps; no such measurements are needed above.

The fixed homogeneous collar, known finite positive contact impedances, known actual electrode voltages and a genuine gap all enter the argument. The result does not claim recovery under unknown contact drift, phase-dependent thermal diffusivity masquerading as power, vanishing contact impedances, or arbitrary anisotropic conductivity. It supplies a finite-electrode calibration for local power data, not whole-sample recovery from finitely many integrated measurements.

Replay: `python3 check.py | cmp - replay.txt` verifies the exact local algebra and Robin scale identities on rational fixtures; the continuation and physical inverse problem are analytic results, not an instrument test.
