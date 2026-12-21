# An exact corner prefactor for the nonanalytic weak-field constitutive law

Research draft, author-side checked. The [two-parameter excess energy bounds](../ct-hotspot-nonlinear-constitutive-separation/README.md) give matching powers. In the supercritical case, when the physical rounding is smaller than the nonlinear core, the normalized excess has a definite **limit** governed by a whole-plane corner problem. Its dependence on the active linear-field amplitude is an exact power that does not depend on the exponent of the local nonlinear term. This is a scalar variational material model, with no measured breakdown or nonlinear response used.

## Statement and universal corner problem

Use the same phase-A active checkerboard junction, affine load and fixed contrast as in the matched-tensor constructions. Put q=1−gamma, p>p_c=2/q, \(\ell=\beta^{1/((p-2)q)}\), \(\alpha=2\gamma/((p-2)q)<1\). Let U be the homogeneous linear singular field on the whole checkerboard plane, normalized as r^gamma Phi(theta) with its full angular extension from the even/odd sector symmetries. The precise normalization of Phi is fixed when defining the coefficient c of the corresponding active mode of the unit-cell linear corrector. Define
\[
 {\cal C}(c)=\inf_w
 \int_{\mathbb R^2}\left[\tfrac12\sigma_{\rm corner}|\nabla w|^2
                      +\tfrac1p|\nabla(cU+w)|^p\right],
 \quad
 \nabla w\in L^2,\quad \nabla(cU+w)\in L^p .
\]
The competitors are local Sobolev functions modulo constants. The constant is positive and finite for c nonzero: cut off the singularity near its tip for a finite competitor, using p>p_c for integrability at infinity, and use the quadratic-versus-power annular dichotomy on one fixed annulus for positivity. For a fixed unrounded active sample, or along any rounded sequence with eps/ell→0 and a convergent selected macroscopic shape parameter, one has
\[
 \frac{W_A(\epsilon,\beta)-W_A(\epsilon,0)}{\beta^\alpha}
      \longrightarrow {\cal C}(c).
\]
Here c is the active projection coefficient of the limiting unrounded cell, which is strictly positive under the prescribed load. This assertion does not cover a finite nonzero ratio eps/ell; the scaled rounded geometry would enter the corner variational problem there. The matched B excess divided by beta^alpha tends to zero, using its uniformly bounded linear field.

## Blow-up of the exact excess, not of an assumed nonlinear profile

Let u_0,eps be the linear cell solution. For any competitor write its difference relative to u_0,eps as \(\ell^\gamma w_\ell(x/\ell)\). The exact quadratic excess identity in the parent, followed by x=ell y, gives precisely the corner excess integrand, with coefficient \(\sigma_{\epsilon}(\ell y)\), reference field \(U_\ell(y)=\ell^{-\gamma}u_{0,\epsilon}(\ell y)\), domain an expanding periodic square and periodic correction w_ell. Both terms have common factor ell^{2 gamma}=beta^alpha because beta ell^{2-pq}=ell^{2 gamma}. The reference linear field is compared modulo additive constants.

For the limiting unrounded cells, the angular expansion gives U_ell→cU strongly in local H¹ and locally in W^{1,p} off the origin. The next sector exponent is \(4-\gamma>1\), since the mixed angular equation has roots from tan²(gamma_j pi/4)=1/K, and the prescribed load enforces the same even/odd sector symmetries. The expansion, angular trace projection and annular regularity estimates are uniform along the compact far-field shape family. Along a converging selected shape parameter the lowest projection coefficient converges by strong H¹ continuity of the periodic correctors and the fixed-radius trace. For rounded cells the old H¹ perturbation bound becomes \(O((\epsilon/\ell)^\gamma)\) in the rescaled coordinate. Off every positive-radius neighborhood of the origin, scaled straight-interface estimates give the gradient difference \(O((\epsilon/\ell)^\gamma/r)\) out to the fixed physical near-field radius divided by ell. Thus the same local convergence holds, including W^{1,p} away from the origin; additive constants can be fixed by the common odd symmetry or an annular mean.

The linear reference tails also obey
\[
 \int_{\{|y|>R\}\cap\mathrm{cell}_\ell}|\nabla U_\ell|^p
 \le C R^{\,2-pq}+C\ell^{\,pq-2}\quad (R\ge1,\ \epsilon/\ell\text{ small}).
\]
Indeed in the checkerboard near-field the physical gradient is bounded by C r^{-q}; outside that fixed physical disk it is uniformly bounded. This makes the rescaled power tail small as R tends to infinity after the blow-up, not just locally convergent.

## Lower and upper limits

For a bounded-excess sequence, the rescaled corrections have bounded local H¹ modulo constants, with globally bounded gradient energy, and the rescaled total fields have bounded Lp gradients. Weak compactness on nested disks, strong convergence of the reference gradient locally, and lower semicontinuity on annuli give the lower bound by the whole-plane functional. In the annuli the coefficient is exactly the limiting angular checkerboard eventually, since eps/ell→0; then exhaust the plane, allowing the excised origin to shrink. The limit is admissible in both gradient spaces. This also gives existence of a plane minimizer by the analogous weak compactness argument, although no uniqueness or explicit profile is needed.

For the upper bound it suffices to use corrections w with compactly supported gradient, chosen zero outside a large ball. To see density in the two energy contributions, cut w after subtracting its mean on an outer annulus. Scaled annular Poincaré bounds the cutoff costs in both gradients by the old annular costs; outside the unit disk ∇U is in Lp, so ∇w also is there. Sending the annulus radius to infinity makes the changes vanish. Fix such a correction w. In a fixed rescaled disk covering its support, prescribe the admissible total field cU+w rather than subtracting a mismatched singular coefficient. Blend to U_ell across a fixed annulus outside that support, where both the reference gradient and potential converge strongly in W^{1,p}; both may use the same additive gauge there. Outside the annulus retain U_ell, as required for affine-periodicity. In the disk the quadratic difference converges by strong H¹ of the reference, including across the tiny rounded core. The power term has its required integrability by construction. The annulus convergence and tail bound complete the upper estimate. This argument avoids assuming the pth moment of the unrounded reference is finite near its tip.

## A load-amplitude law

U is homogeneous of degree gamma. For c≠0 use \(y=|c|^{1/q}z\) and rescale the competitor amplitude by \(c |c|^{\gamma/q}\). Both terms acquire the factor \(|c|^{2/q}\), the second because \(p+(2-pq)/q=2/q\). Invert the scaling for the opposite bound. Hence
\[
 {\cal C}(c)=|c|^{p_c}{\cal C}(1).
\]
The normalized weak-nonlinearity correction has an amplitude power p_c set by the linear junction singularity, **not** by the local material's p; the universal plane minimum still depends on p and the contrast. The claim is meaningful only on loads activating that leading mode. It neither asserts a numerical value for the variational constant nor extrapolates to a strain failure law.

The supplied exact checker reproduces those scaling identities, while the existence of the limit is analytic. See the earlier matched-tensor and weakly nonlinear constructions in this branch for the geometry and uniform bounds.

    sha256sum -c SHA256SUMS
    python3 check.py | cmp - replay.txt
