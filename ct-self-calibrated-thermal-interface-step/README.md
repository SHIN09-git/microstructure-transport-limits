# Six local thermal samples can self-calibrate an ideal two-material interface

Theoretical author-side note, not peer reviewed or tested on a material. The [known thermal blur inversion](https://github.com/SHIN09-git/microstructure-transport-limits/tree/8ea37bb8090d618c94c7d184479dfe506442b47b/ct-interface-power-spectrum-two-thermal-samples) assumes a common known heat diffusivity and capacity. This note removes them in a **flat, locally uniform, perfectly transmitting two-half-space step model**. With three samples on each side, a nonzero electrical-to-temperature step identifies both thermal diffusivities, the thermal capacity ratio, and relative electrical interface power contrasts. Absolute capacity and absolute power remain jointly scale-ambiguous.

## Model and forward law

On the two flat half-spaces let positive volume heat capacities be \(c_\pm\), scalar thermal conductivities \(k_\pm\), thermal diffusivities \(\alpha_\pm=k_\pm/c_\pm\), and effusivities \(e_\pm=\sqrt{k_\pm c_\pm}=c_\pm\sqrt{\alpha_\pm}\). They are individually unknown. A calibrated instantaneous and spatially uniform electrical loading time-profile deposits a piecewise-constant bulk energy matrix \(H_\pm\) across the interface, up to any one common calibrated conversion factor. Its associated initial temperature matrix is \(T_\pm=H_\pm/c_\pm\). For tensor electrical conductivities, \(H_\pm\) includes the two drive powers and their polarized cross term. The heat equation is linear; the cross matrix is obtained by polarization, not by measuring a signed temperature rise under a physically negative heating. Thermal contact resistance, interfacial thermal storage, phase changes, changing electrical currents as it heats and elevated specimen boundaries are excluded.

Solving the one-dimensional heat equation on each side with continuous temperature and flux gives the constant interface matrix
\[
 T_*=\frac{e_- T_-+e_+ T_+}{e_-+e_+}.
\]
At inward distance \(x>0\) on side \(\pm\) and time \(t>0\),
\[
 Y_\pm(x,t)=T_\pm+(T_*-T_\pm)\operatorname{erfc}\!\left(x/(2\sqrt{\alpha_\pm t})\right).
\]
The same formula applies entrywise. The sign check comes from \(\partial_x Y_\pm|_{x=0}=(T_\pm-T_*)/\sqrt{\pi\alpha_\pm t}\) in each inward normal direction; opposite outward heat fluxes give \(e_+(T_+-T_*)+e_-(T_--T_*)=0\).

## Recovering the two diffusivities without knowing the amplitude

At one fixed known time \(t\), choose three inward distances \(0<x_1<x_2<x_3\) on each side, with the physical interface registered. Assume \(T_+\ne T_-\) as matrices. On each side \(T_*-T_\pm\ne0\) and all two-point differences are collinear. Therefore the observable ratio
\[
 {\|Y(x_1)-Y(x_2)\|_F\over\|Y(x_2)-Y(x_3)\|_F}
 =
 {\int_{x_1}^{x_2}e^{-\lambda r^2}dr \over
  \int_{x_2}^{x_3}e^{-\lambda r^2}dr},
 \qquad \lambda=(4\alpha t)^{-1},
\]
contains no thermal amplitude. Its logarithmic derivative in \(\lambda\) equals the right-interval weighted mean of \(r^2\) minus the left-interval weighted mean, which is strictly positive. Thus the ratio determines \(\alpha\) uniquely, independently for both sides. There is no need to know \(\alpha\) when setting the distances, as long as they are physically distinct and the ratio is numerically resolvable. For a shrinking-time experiment use \(x_j=b_j\sqrt t\) with fixed distinct \(b_j>0\), so the dimensionless ratio does not collapse automatically.

Then recover \(T_\pm,T_*\) on each side by the ordinary intercept and slope of the matrix values versus the now-known complementary-error-function factor. Agreement of the two reconstructed \(T_*\)'s is a model check, not another independent datum. The vectors obtained by flattening \(T_*-T_-\) and \(T_+-T_*\) are positively proportional. Their ratio is \(e_+/e_-\), for example by a Frobenius inner product of the first against the second divided by the second's squared norm. Therefore
\[
 \frac{c_+}{c_-}=\frac{e_+}{e_-}\sqrt{\frac{\alpha_-}{\alpha_+}}.
\]
Substitute \((c_+/c_-)T_+\) and \(T_-\) for the two electrical power matrices: they equal \(H_+/c_-\) and \(H_-/c_-\) with the same unknown factor, hence exactly preserve the generalized eigenvalues. The [spectral interface result](https://github.com/SHIN09-git/microstructure-transport-limits/tree/8ea37bb8090d618c94c7d184479dfe506442b47b/ct-interface-power-spectrum-two-thermal-samples) then gives the magnitude of the determinant-scale log jump and relative normalized normal anisotropy, under its independent tangential/flux condition. Thermal scale invariance remains: multiplying both \(c_\pm,k_\pm,H_\pm\) by one positive factor changes none of the temperature samples. No absolute thermal or electrical scale is inferred.

If \(T_+=T_-\), the temperatures are constant and no diffusivity or capacity asymmetry is identifiable from them in this model. In particular a proportional electrical power jump can be hidden by the matching heat-capacity ratio. Even away from that exact degeneracy, small temperature contrast leads to poor conditioning. On any compact positive parameter range with a fixed lower bound on the temperature-jump norm and well-separated dimensionless samples, all of the finite steps are locally Lipschitz (the ratio derivative is continuous strictly nonzero on that compact range). This observation covers calibrated noise perturbations only under those nondegeneracy assumptions; it is not an optimal sampling statement.


## Nonzero unknown thermal contact resistance: three time moments per side

There is a different temperature-read protocol if the flat interface has an unknown **finite positive** constant thermal resistance \(R\) (temperature jumps by \(R\) times flux), but no thermal interface capacity. Fixed-time error-function fits for perfect contact must not be used unchanged. Take one fixed distance \(x_\pm>0\) on each side, record its time trace and its own initial \(T_\pm\), and form the temporal Laplace moments of the deviation at three distinct positive rates. This is a time-trace idealization, **not** six instantaneous readings. For nonzero \(\Delta T=T_+-T_-\), the Laplace flux and corresponding deviations in the two half-spaces are
\[
 \widehat q(s)=\frac{\Delta T}{R\sqrt{s}(\sqrt{s}+\beta)},\qquad
 \widehat{(Y_\pm-T_\pm)}(x_\pm,s)
  =\frac{\mp\,\Delta T\,e^{-d_\pm\sqrt{s}}}
          {R e_\pm\,s(\sqrt{s}+\beta)},\qquad
 d_\pm=x_\pm/\sqrt{\alpha_\pm},\quad
 \beta=(e_+^{-1}+e_-^{-1})/R.
\]
Indeed the two surface deviations from their initial values are \(\mp\widehat q/(e_\pm\sqrt{s})\), and the surface temperature difference is \(R\widehat q\). Solving that equation gives the flux, and decaying propagation into a half-space gives the stated exponent. This standard half-space heat mechanism is distinct from finite-thickness heat exchange; for example [Jain](https://doi.org/10.1016/j.ijheatmasstransfer.2022.123721) discusses the roles of both effusivity and diffusivity as finite sizes enter. The finite-contact inverse use of the transforms here is the subject of the note.

Writing \(z=\sqrt s\), each observed log magnitude
\[
 G_\pm(z)=\log\!\left(s\,\|\widehat{Y_\pm-T_\pm}\|_F\right)
 =\log C_\pm-d_\pm z-\log(z+\beta),
 \qquad C_\pm=\|\Delta T\|_F/(R e_\pm)
\]
has one common **nonlinear curvature** term. The second divided difference of \(G_\pm\) at three distinct \(z\)'s cancels the intercept and slope. It is strictly positive and strictly decreases in \(\beta>0\): \(-\log(z+\beta)\) is strictly convex in \(z\), and its \(\beta\)-derivative \(-1/(z+\beta)\) is strictly concave in \(z\). Therefore either side's second divided difference determines \(\beta\) uniquely, and the other side is a consistency check. Fit the remaining affine slope and intercept on each side to recover \(d_\pm\) and \(C_\pm\), hence \(\alpha_\pm\), the effusivity ratio \(e_+/e_-=C_-/C_+\), the two products \(R e_\pm=\|\Delta T\|_F/C_\pm\), and the capacity ratio as before. Absolute capacities, conductivities, electrical deposited energies and thermal resistance separately remain unidentifiable under the exact common scaling \(c,k,H\mapsto \mu(c,k,H)\), \(R\mapsto R/\mu\).

The magnitude calculation is stable only away from zero amplitudes and parameter extremes; the limiting perfect-contact formula has no such finite curvature (use the first model), and an effectively insulated interface loses signal. Finite recording windows create a separate error: if the deviation is uniformly bounded by \(M\), truncating an unnormalized Laplace moment at time \(T\) costs at most \(M e^{-sT}/s\); a log-magnitude error bound still requires a certified lower signal. The unknown resistance result is for the exact flat half-space problem and **does not** follow by replacing arbitrary real finite-geometry long-time data with a local tangent step. It is an alternative in the known model, with no device conclusion.

## Local applicability, no experimental claim

The tangent-half-space approximation is asymptotically justified for a regular interior interface between two locally piecewise-constant thermal phases, with one-sided continuous initial power densities. For \(t\downarrow0\), rescale \(x=p+\sqrt t\,y\) and physical time by \(t\). The thermal coefficients converge locally almost everywhere to the two tangent half-spaces, the initial temperature converges locally in \(L^2\) to the initial step, and the outer boundary recedes. Bounded-energy weak compactness and local parabolic Hölder bounds at positive times identify all limits as the unique bounded step heat solution. Thus the six dimensionless sample positions give the above limits. This statement gives \(o(1)\), not a uniform error rate for curved interfaces with different unknown thermal coefficients, and assumes the interface is known and separated from other jumps. Real images, thermal contact resistance, uncertain timing or out-of-plane heat loss need independent modeling and calibration.

Replay: `python3 check.py | cmp - replay.txt`. It checks a rational trace/capacity calculation and an illustrative numerical monotonicity sequence; the strict monotonicity is proved by the Gaussian interval identity, not inferred from the sample.
