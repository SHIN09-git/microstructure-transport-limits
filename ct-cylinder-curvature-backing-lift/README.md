# Cylinder curvature lifts the planar film's cubic backing ambiguity

Research draft, author-side checked. In the [flat finite-backing coating](../ct-reactive-film-finite-backing-stability/README.md), a small inverse backing strength u=1/H can be masked to order u³ by changing the normal scale. On a **known cylindrical** film, two tangential modes of the same surface eigenvalue but different directions have different curvature corrections; their difference exposes a term linear in eps u, where eps is physical coating thickness. With a designed local five-read protocol the sharp signal size near the hard-back endpoint is u³+eps u after compensating nuisance coefficients. This is a controlled thin-shell mathematical result with fixed known geometry, not a sensitivity measured on a catalyst or an assertion that curvature generically helps in arbitrary pores.

## 1. Cylindrical shell and orientation readout

Use the inner cylinder Gamma of radius R with axial coordinate periodically closed at length 2 pi R, and thickness eps>0 along its outward normal. In shell coordinates r=eps t, 0<t<1, take normal diffusivity a eps, two equal tangential diffusivities b/eps, volumetric reaction mu/eps, and static Robin coefficient H on the outer face (H=infinity is a Dirichlet back). These scalings keep a,b,mu in the limiting product film. The inner admittance is the physical inward flux relative to an imposed inner trace, normalized by the inner surface measure. Circumferential and axial waves of the same integer index m have the same inner surface eigenvalue lambda=m²/R². Their normalized radial forms for a mode with trace 1 are respectively
\[
 E_{\rm az}(v)=
 \int_0^1\!\left[(1+\epsilon t/R)(a|v'|^2+\mu |v|^2)
       +\frac{b\lambda}{1+\epsilon t/R}|v|^2\right]dt
       +H(1+\epsilon/R)|v(1)|^2,
\]
\[
 E_{\rm ax}(v)=
 \int_0^1(1+\epsilon t/R)(a|v'|^2+(\mu+b\lambda)|v|^2)\,dt
       +H(1+\epsilon/R)|v(1)|^2.
\]
For H=infinity restrict to v(1)=0; these minima give the mode admittances. This is exact cylinder geometry, not an approximation replacing a curved mode by a flat wave. In particular Y_az<Y_ax for eps>0 and lambda>0, since the positive tangential integrand is strictly smaller azimuthally on any admissible minimizer.

At eps=0 both minimizers are the same F, the product film profile. Differentiating the form value at its stationary minimizer gives
\[
 C_{\rm dif}:=\partial_\epsilon (Y_{\rm az}-Y_{\rm ax})|_0
 =-\frac{2b\lambda}{R}\int_0^1 t\,|F(t)|^2\,dt.
\]
There is no rim source term in this difference: the outer area multiplier is identical. The same formula follows from the general metric factor for a thin layer, but here no thin-layer limit theorem is needed. The exact radial ODE with v(1)+u a v'(1)=0 gives analytic dependence on eps and u through zero in a neighborhood of the positive parameters: the boundary determinant is nonzero at eps=u=0 by positive Dirichlet energy. Consequently the normalized orientation difference divided by eps extends smoothly there and equals C_dif at eps=0. These analytic statements refer to the ODE and are uniform for the finitely many modes used.

## 2. First-order recovery of the masked backing

Use P=ab, Q=a mu and the compensated optical length L=1/a+u. These are the stationary nuisance coordinates; the compensated variable in the parent is 2L. Let D=sqrt(P lambda+Q) and p=t/a. At fixed P,Q,L the flat reference profile is exactly
\[
 F(t)=\frac{\sinh(D(L-u-p)+\operatorname{artanh}(Du))}
              {\sinh(D(L-u)+\operatorname{artanh}(Du))}
\]
near u=0, where the expression means the physical solution only on 0<=p<=L−u. This follows by imposing the back law on the two normal exponentials. Its inner optical shape equals \(\sinh(D(L-p))/\sinh(D L)+O(u^3)\), uniformly on that interval, since artanh(Du)−Du=O(u³). The flat input admittance consequently hides u to order three as in the parent.

After p substitution the curvature difference is
\[
 C_{\rm dif}(u)=-\frac{2P\lambda}{R}a
                 \int_0^{L-u}p\,|F(ap)|^2\,dp .
\]
The integrand vanishes at the limiting upper boundary p=L and the leading profile has no linear change at fixed p. Since a=1/(L−u), at u=0
\[
 C_{\rm dif}'(0)=a_0 C_{\rm dif}(0)\ne0
 \quad (\lambda>0).
\]
For example the moment in this formula at u=0 equals \(1/(4D^2)-L^2/(4\sinh^2(DL))>0\). Thus the curvature difference, unlike the planar trace, genuinely reads the first-order inverse backing strength in the compensated coordinates. This does not just rely on its absolute sign at one u.

## 3. Sharp joint inverse near a known hard-back reference

Fix a positive reference (P,Q,L,u=0). Choose four distinct axial eigenvalues as in the four-designed-mode finite-backing result, so at eps=0 the map has full differential rank in (P,Q,L,w) with w=u³ near the hard endpoint. There exist such modes in the cylinder spectrum: keep two low distinct modes and choose two sufficiently high axial modes. Among the first three selected axial values choose one positive value and add its azimuthal partner as the fifth read. At u=0 the first three axial values have full rank in the three nuisance parameters by the independent absorbing-film curvature criterion in the [unknown backing result](../ct-reactive-film-unknown-backing/README.md). Thus even the four-read subset consisting of these three axial data and their azimuthal partner has a local Lipschitz inverse, with stability factor O(1/eps) for the raw data, by the nonzero normalized orientation derivative. The fifth is used to get the joint sharp crossover.

Here is a local uniform argument with all five reads. Use the first three axial values y as coordinates instead of P,Q,L, solving those parameters smoothly as functions of (y,u,eps) by the implicit function theorem. At eps=0 these nuisance parameters have no linear or quadratic dependence on u at fixed y, since all planar outputs do not, and the fourth axial observable has expansion const(y)+gamma(y) u³+O(u⁴) with gamma nonzero by the rank in w. At small eps the u derivative of that fourth observable differs from its flat counterpart by O(eps). For fixed y its difference between u and v therefore has magnitude at least
\[
 c|u^3-v^3|-C\epsilon |u-v|,
\]
interpreted as a useful inequality when the right side is positive. The normalized orientation difference, after the same nuisance elimination, has derivative bounded away from zero in a fixed small u neighborhood, because the nuisance u derivative is zero at the flat hard endpoint and C_dif' is nonzero. Its raw difference has magnitude at least c eps |u-v|. All these estimates persist on a small common data neighborhood.

For arbitrary two local parameter tuples, variation in y is bounded by their raw measurement difference delta_meas and may be removed in the comparison at a cost O(delta_meas) (for the orientation channel its raw dependence is O(eps)). Combining the two inequalities gives
\[
 |u^3-v^3|+\epsilon|u-v|\le C\,\delta_{\rm meas}.
\]
Along the family with fixed first three reads, the reverse upper data bound follows from the same analytic expansions, so the combined powers are sharp. In particular comparisons to u=0 yield the crossover signature u³+eps u and error scale at most min(delta_meas^{1/3},delta_meas/eps) for the backing variable, with the transition at delta_meas of order eps^{3/2}. The terms represented by the nuisance coordinates are recovered in these local fits; a free unknown geometry or thickness would supply additional unknowns not covered by the argument.

The fixture checks the sign and exact bounds of the weighted normal-profile moment at a rational reference. The wider identifiability is the analytic deduction above. No claim is made about actual availability of those high eigenmode reads, uncertain shell thickness, or arbitrary rough three-dimensional coatings.

    sha256sum -c SHA256SUMS
    python3 check.py | cmp - replay.txt
