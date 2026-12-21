# Exact finite-rounding crossover and the logarithmic critical coefficient

Research draft, author-side checked. This completes the limiting coefficient description for the [nonlinear hotspot pair](../ct-hotspot-nonlinear-constitutive-separation/README.md) beyond its [unrounded-core prefactor](../ct-hotspot-corner-variational-prefactor/README.md). At comparable geometric and nonlinear core scales, there is a rounded whole-plane energy with a parameterized limiting coefficient. When rounding is stronger, the coefficient becomes an ordinary infinitesimal power moment of the rescaled rounded field. At the borderline exponent it is instead an explicit angular logarithmic coefficient, independent of the rounding template at leading order. These are exact scalar cell-model limits; no numerical value of the new plane minimum or measured nonlinear law is claimed.

## Rounded reference on the whole plane

Keep the angular exponent gamma, q=1−gamma, p_c=2/q, and nonlinear radius ell=beta^{1/((p−2)q)}. Work along the matched shape family, with any subsequence of selected parameters converging, so the limiting unrounded active linear singular term is cU, U=r^gamma Phi(theta), c>0. Let sigma_t be the original homogeneous checkerboard corner for t=0 and otherwise that corner rounded by the fixed unit template scaled to radius t. The plane linear reference is
\[
 U_t^c=cU+h_t,\qquad
 \int\sigma_t\nabla h_t\cdot\nabla\phi
 =-\int(\sigma_t-\sigma_0)\nabla(cU)\cdot\nabla\phi,\quad
 \nabla h_t\in L^2(\mathbb R^2).
\]
The right side is supported in B_t and has norm O(t^gamma); coercivity gives existence and uniqueness modulo constants in the homogeneous energy space. Compactly supported tests are dense there by subtracting an annular mean and cutting off, using the scaled annular Poincaré inequality. For t>0 the total reference has bounded gradient locally on its fixed rounded, piecewise smooth template, and decays in gradient at infinity as the homogeneous term plus O(t^gamma/r): the latter follows from exterior straight-interface gradient estimates on annular disks and the global perturbation energy. For p>p_c this gives \(\nabla U_t^c\in L^p\) for t>0. Scaling and uniqueness give \(U_t^c(y)=c t^\gamma U_1^1(y/t)\) up to constants.

Define the finite-ratio energy
\[
 {\cal C}_t(c)=\inf_w\int_{\mathbb R^2}
       [\tfrac12\sigma_t|\nabla w|^2+
          \tfrac1p|\nabla(U_t^c+w)|^p],
 \qquad \nabla w\in L^2,\ \nabla(U_t^c+w)\in L^p .
\]
When t=0 it is the earlier plane problem; at positive fixed t there is the simple admissible trial w=0. The minimum is positive for c nonzero by an annular quadratic/power dichotomy beyond the rounded region.

## Finite ratio and convergence of the linear reference

For p>p_c and eps/ell→t∈[0,infinity) finite,
\[
 \frac{W_A(\epsilon,\beta)-W_A(\epsilon,0)}{\ell^{2\gamma}}
       \longrightarrow {\cal C}_t(c).
\]
To justify the possibly nonzero rounding ratio, rescale the difference of the rounded and unrounded linear cell correctors by ell at the matching affine load. Its gradient on the expanding periodic square is bounded in L² and solves the perturbation equation with forcing \((\sigma_0-\sigma_{\epsilon/\ell})\nabla U_{\rm ideal,\ell}\) supported in a fixed disk, where the ideal rescaled field converges strongly locally in H¹ to cU by the angular expansion. This forcing converges strongly in L² to the plane forcing above, since the scaled templates converge almost everywhere and are uniformly bounded. The weak gradient limit solves the plane equation, and the energy identities upgrade convergence to strong local H¹: the global weighted energy equals the pairing of the strongly convergent supported forcing with the weak gradient, which converges to the plane energy. This matches its lower semicontinuous bound under the locally converging coefficients. The limiting total field is therefore U_t^c.

In annuli outside the fixed rounded region the gradient difference obeys the same scale-invariant straight-interface bound as before. The pth power tails of the linear references outside radius R are bounded by \(C R^{2-pq}+C_t R^{2-p}+C\ell^{pq-2}\) for large R, from the homogeneous term, its perturbation energy and the physical-cell far field. Away from interfaces the local gradients converge strongly; on rounded regions at positive fixed t, local uniform gradient bounds (fixed rescaled smooth templates) and H¹ convergence also give local strong Lp of gradients. At t=0 the possible corner singularity is treated by prescribing the total admissible plane field in a fixed inner disk instead of fitting the linear p-moment there.

Now use the exact excess identity and scale by ell. For the lower limit, bounded quadratic correction gradients and bounded total Lp gradients give weak convergence locally. The local coefficient factors converge strongly on bounded test fields by dominated convergence, giving lower semicontinuity of the weighted quadratic integral, and then exhaust the plane. For the upper limit it suffices to use compactly supported corrections obtained by cutting after subtracting outer annular means; the two scaled annular Poincaré inequalities prove their density in the two integrals. Glue the admissible total plane field to the rescaled original reference in an outer annulus outside all rounding supports; gradient convergence there and the uniform tails give the limit. This proves the formula including t=0 and yields \({\cal C}_t(c)\to{\cal C}_0(c)\) as t goes to zero by the same argument on fixed planes. Rescaling space by \(|c|^{1/q}\) also gives \({\cal C}_t(c)=|c|^{p_c}{\cal C}_{t/|c|^{1/q}}(1)\).

## Strong rounding and exact critical behavior

If p>p_c and eps/ell→infinity, rescale by eps instead. The rounded linear field converges to U_1^c and its gradients converge strongly in Lp over the expanding domain (local smooth template bounds plus the previous tail estimate). In units beta eps^{2-pq} the quadratic correction has prefactor \(1/[2m]\) with \(m=\beta/\epsilon^{(p-2)q}\to0\). The zero correction gives the upper bound. Bounded competitors then have quadratic-norm correction tending to zero and their weak Lp total gradient has limit \(\nabla U_1^c\). Therefore
\[
 \frac{W_A(\epsilon,\beta)-W_A(\epsilon,0)}{\beta\,\epsilon^{2-pq}}
 \longrightarrow \frac1p\int_{\mathbb R^2}|\nabla U_1^c|^p .
\]
Equivalently \({\cal C}_t(c)\sim \frac{|c|^p}{p}t^{2-pq}\int|\nabla U_1^1|^p\) as t grows: rescale its plane form by t and let its effective p-penalty tend to zero, using the same bounded-competitor argument. This is also an exact direct double limit, not merely interchange of two formal expansions.

For p=p_c put R=max(eps,ell). Regardless of how their ratio varies,
\[
 \frac{W_A(\epsilon,\beta)-W_A(\epsilon,0)}
      {\beta\log(1/R)}
 \longrightarrow
 \frac{|c|^p}{p}\int_0^{2\pi}
       \big(\gamma^2\Phi^2+(\Phi')^2\big)^{p/2}\,d\theta .
\]
The ideal linear pth power has radial density exactly r^-1 at leading order. On annuli above a fixed multiple of R, the rounding error in the linear gradient is \(O(\epsilon^\gamma/r)\), or relative to the natural singular scale \(O((\epsilon/r)^\gamma)\); its accumulated error in the linear p-moment is O(1) as R→0. Higher angular exponents and exterior smooth fields add O(1). For the upper bound use the rounded linear trial if eps dominates and otherwise cut off inside ell as in the parent (cost O(beta)). For the lower bound, a near-minimizer has squared L² gradient correction O(beta log(1/R)) by the exact excess identity. Use the supporting hyperplane inequality for |grad u|^p/p on the annulus from \(R^{1-\delta}\) to a fixed small radius. Its error from replacing the competitor by the linear reference is bounded by \(C\sqrt{\beta\log(1/R)}\,R^{-(1-\delta)\gamma}=o(\log(1/R))\): here \((2p-2)q=2+2\gamma\) and beta<=R^{2 gamma}. The annulus retains fraction 1−delta of the leading logarithm; let delta decrease to zero. This proves the coefficient rather than just an order estimate. The same comparison applies along limiting matched shape parameters, with their corresponding c; the bounded-field twin has only order beta.

All of these limits refer to the explicit scalar nonlinear energy and fixed rounding template. They do not assert that two independently manufactured rounded corners with the same nominal radius share the strong-rounding coefficient; that coefficient measures the template-dependent rounded reference.

    sha256sum -c SHA256SUMS
    python3 check.py | cmp - replay.txt
