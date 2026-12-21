# Unknown curved-film thickness restores a cubic backing ambiguity

Research draft, author-side checked. A [known cylindrical thickness](../ct-cylinder-curvature-backing-lift/README.md) lets curvature distinguish a first-order deviation from a perfectly absorbing back. If the shell thickness is instead unknown, a joint adjustment of normal scale, thickness and terminal resistance removes that first-order information **for every fixed mode**. The resulting ambiguity is cubic again, despite nonzero curvature and access to azimuthal and axial excitations. Nevertheless five suitably designed exact local reads suffice for joint calibration in a compensated parameterization, with the cube-root loss in inverse backing strength genuinely sharp. The geometry is a known inner cylinder and a thin smooth conformal shell, not an arbitrary unmeasured product.

## 1. A virtual absorbing extension

Use the optical coordinate p=t/a of the parent, write p_b=1/a and gamma=eps a. Physical radius increment along the shell is gamma p, so the metric factor is J(p)=1+gamma p/R. Keep the two bulk products P=ab and Q=a mu. For each selected orientation and surface eigenvalue, the mode equation in optical coordinates has the form
\[
 -(J F')'+J K_j(p) F=0,\qquad K_j=Q+P\lambda_j m_j(p).
\]
Here m_axial=1 and m_azimuthal=J^-2. The back condition is F(p_b)+u F'(p_b)=0 with u=1/H. The inner flux normalization is the same as before (J(0)=1). These equations are exact for the cylindrical shell.

For fixed P,Q,gamma, pick an optical virtual length L and the absorbing comparison film ending at p=L. For each mode normalize its terminal solution at L by F_j(L)=0, F_j'(L)=−1. If that film is shortened to p_b=L−d, its effect on its front section is exactly reproduced by the equivalent inverse Robin strength
\[
 u_{\rm eff,j}(d)= -F_j(L-d)/F'_j(L-d).
\]
Writing g=J'(L)/J(L), g'=(J'/J)'(L), Taylor's formula yields
\[
 u_{\rm eff,j}(d)=
 d-\tfrac12g d^2+
 \bigl(g^2/6+g'/3-K_j(L)/3\bigr)d^3+O(d^4).
\]
For instance F_j''(L)=g and F_j'''(L)=g'−g²−K_j(L), which gives the displayed ratio. The linear and quadratic corrections are **common to every mode**, even with the known nonzero curvature, because the shell geometry enters those orders but the mode potential does not.

Use the constant mode lambda=0 to choose d=d(u) by u_eff,0(d)=u; the solution exists analytically near zero with d=u+O(u²). Now shorten to p_b=L−d(u), keep gamma fixed, and choose the actual uniform inverse backing strength u. The true physical thickness and normal coefficient are
\[
 \epsilon=\gamma(L-d(u)),\qquad a=1/(L-d(u)).
\]
This is a different allowed film when thickness is not calibrated. Its constant-mode admittance agrees **exactly** with that of the virtual absorbing film. For each other fixed mode the mismatch between u and u_eff,j is
\[
 u-u_{\rm eff,j}(d(u))
  = \big(K_j(L)-Q\big)u^3/3+O(u^4).
\]
The regular radial boundary-value ODE has a smooth map from its Robin parameter u to the inner admittance at u=0. Consequently every selected mode changes by at most O(u³). Its leading coefficient is nonzero for a nonconstant mode: differentiation with respect to u at a hard termination gives the negative term −J(p_b)|F_{\rm tr=1}'(p_b)|². This follows also by differentiating the Robin energy J|F(p_b)|²/u and using F(p_b)=−uF'(p_b); the slope is strictly nonzero since a solution with both terminal data zero cannot have prescribed inner trace 1. All this is uniform over any fixed finite set, or over a fixed compact admissible range of mode eigenvalues.

Thus even though known thickness would detect eps u through orientation, the unknown thickness absorbs its rank contribution. The construction supplies a lower bound of order delta_meas^{1/3} for recovering u in the local noise model, even granting all modes in a fixed compact interval. It does not rule out a different observation such as a directly measured physical thickness or data at scales allowed to vary singularly with u.

## 2. Five local reads also achieve the cubic scale

Use coordinates (P,Q,L,gamma,w), with w=u³ and the exact base-mode matching relation above defining the actual physical a,eps. For any fixed number of modes the output map is C¹ in these coordinates through w=0. Indeed it is analytic in u with zero first and second u coefficients at each fixed P,Q,L,gamma, so the composition with signed cube root extends C¹. This also shows the first two cancellations are not an artifact of looking at a single pair.

At gamma=0 select four distinct axial eigenvalues as in the [designed flat four-mode result](../ct-reactive-film-finite-backing-stability/README.md). Their Jacobian in (P,Q,L,w) is full rank at w=0. To check compatibility of compensation charts, the planar virtual length in this note shortens by d(u)=artanh(sqrt Q u)/sqrt Q=u+(Q/3)u³+O(u^5). Relative to the linear compensated coordinate of the earlier proof, this is just a smooth triangular change of L by a multiple of w to first order, preserving the four-column rank.

Add the azimuthal partner of any one positive selected axial eigenvalue. Their difference at gamma=0 is identically zero for all P,Q,L,w, but its derivative in gamma at w=0 is
\[
 -\frac{2P\lambda}{R}\int_0^L p\,
       \left|\frac{\sinh(D(L-p))}{\sinh(DL)}\right|^2dp \ne 0,
 \qquad D=\sqrt{P\lambda+Q}.
\]
Indeed axial and azimuthal tangential factors are J and J^-1 respectively, while all common factors cancel. The full five-read Jacobian in the new coordinates is therefore nonsingular at gamma=w=0. It remains locally nonsingular for all sufficiently small known-inner-radius thin-shell reference points near this one, including small positive unknown gamma. The measured data recover P,Q,L,gamma,w with local Lipschitz bounds, and converting w back to u incurs the sharp cube-root loss. This is a local five-mode construction, not global uniqueness for arbitrary modes or thick coatings. The hard-back comparison and the rank statement are distinct: one gives the sharp loss in a raw parameter, while the other gives useful stable compensated calibration.

The rational checker verifies the shortened-extension series. No experimental radius precision or ability to read high modes has been assumed.

    sha256sum -c SHA256SUMS
    python3 check.py | cmp - replay.txt
