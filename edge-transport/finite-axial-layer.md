# An explicit finite-layer error for tapered conductivity contacts

Research draft, not peer reviewed. This replaces the unquantified fine-layer limit of [the axial layering note](axial-layer.md) by a conservative sufficient finite design. It applies to that fixed cubic period, fixed finitely many tapered cores, scalar binary phase conductivity \(1,\eta\), \(0<\eta\le1\), and the specified axial volume coordinate. Geometry constants are independent of core radius \(\lambda\), duty fraction \(f\), pitch and contrast. This is not a practical layer-count recommendation, an optimal rate or a fabrication guarantee.

Let the normalized axial coordinate be \(t\in[0,1]\), and let
\(\zeta(t)=4t^3\) for \(0\le t\le1/2\), equal to \(1-4(1-t)^3\) thereafter. Insert \(n\) binary laminate periods in the \(\zeta\) coordinate, high on each period's duty interval of relative length \(f\). The piecewise constant comparison tensor \(A\) equals the nominal coefficient outside the cores; in a core with axis \(t\) it is \(\mathrm{diag}(\bar a,\bar a,a_H)\) in the transverse/axial basis, with
\(\bar a=f+(1-f)\eta\) and \(a_H=(f+(1-f)/\eta)^{-1}\).
Write \(K_n,K_A\) for the finite binary and comparison effective tensors. For some fixed \(C_4\ge1\), the \(L^4\) norm bound of the gradient Helmholtz projection on the fixed three-torus, set
\[
 \beta=\frac{\eta}{2(1+\log C_4)},\qquad
 \gamma(\eta)=\frac{\beta}{3+\beta}.
\]
There exists a finite geometric constant \(C\) such that
\[
                  \|K_n-K_A\|\le C\,\eta^{-5}n^{-\gamma(\eta)}.
\]
Constants are uniform over \(f,\lambda\in[0,1]\) for the allowed geometry (use the same maximum tube slope \(\kappa\)); \(\lambda=0\) requires no estimate. The power of \(\eta\) is only a convenient bound.

## 1. Uniform integrability and strip smoothing

For \(|e|=1\) let \(F=e+\nabla u_A\) be the optimal comparison field and \(J=AF\) its flux. Let \(P\) denote the mean-zero orthogonal \(L^2\) projection onto periodic gradients; the torus Riesz transform bound gives its finite norm \(C_4\) in \(L^4\). On \(L^p\), with \(1/p=(1-\theta)/2+\theta/4\), interpolation gives \(\|P\|_p\le C_4^\theta\). For \(B=I-2A/(1+\eta)\), the Euler equation is \(F=e+PBF\), and \(\|B\|_\infty\le (1-\eta)/(1+\eta)\). Take \(\theta=\eta/(1+\log C_4)\); the contraction factor is at most \(e^{-\eta}\) (at \(\eta=1\) it is zero). Thus the Neumann solution in \(L^p\) is the same as the energy solution in \(L^2\), \(\|F\|_p+\|J\|_p\le C\eta^{-1}\), and \(\beta=1-2/p\). This is the periodic near-\(2\) argument underlying the classical [gradient integrability theorem of Meyers](https://www.numdam.org/item/ASNSP_1963_3_17_3_189_0/).

Take smooth periodic convolutions \(F_\rho,J_\rho\) at scale \(0<\rho<\rho_0\) with nonnegative mollifier. They preserve mean, gradient and divergence constraints, have \(L^p\) norms at most \(C\eta^{-1}\) and \(L^2\) derivative norms \(C\eta^{-1}/\rho\). The \(\rho\)-neighborhoods of the nominal planar interfaces and the conical core boundaries have volume \(O(\rho)\) uniformly in \(\lambda\). For each fixed axis, the annular shell about the core has thickness bounded by \(C\rho\) using the uniform Lipschitz slope of its radius, and end strips of length \(O(\rho)\) are harmless. Thus Hölder puts \(O(\eta^{-2}\rho^\beta)\) of squared norm of either field in all affected strips. Jensen's inequality applied to the locally constant comparison coefficient away from the strips, and its global bounds thereon, give
\[
 \int F_\rho^\top A F_\rho\le\int F^\top A F+C\eta^{-3}\rho^\beta,\quad
 \int J_\rho^\top A^{-1}J_\rho\le\int J^\top A^{-1}J+C\eta^{-3}\rho^\beta.
\]
Indeed one can apply Jensen pointwise with \(A(x)\) and then swap integrals, replacing \(A(x)\) by \(A(y)\) whenever the two support points are off the interface strip; for the inverse use \(\|A^{-1}\|\le\eta^{-1}\). No interface Sobolev regularity is assumed.

## 2. Correctors with a tapered axial coordinate

Let \(a_h(t)\) denote the fine coefficient on the core, \(h=1/n\). On the trimmed interval \([\rho,1-\rho]\) every zero-period-mean scalar \(g\) of the fast variable, evaluated at \(\zeta(t)/h\), has a primitive bounded in sup norm by \(C h\rho^{-2}\|g\|_\infty\). To see this, take a periodic primitive \(G\) with \(\|G\|_\infty\le\|g\|_\infty\), and integrate
\(g(\zeta/h)=(h/\zeta')\,dG(\zeta/h)/dt\)
from the midpoint. Both \(1/\zeta'\) and its total variation on the interval are \(O(\rho^{-2})\); the two halves may be treated separately. Take primitives \(\Psi,\Phi\) of \(a_H/a_h-1,a_h/\bar a-1\), which are mean zero in the fast variable. Their sup norms on the trim are \(O(\eta^{-1}h\rho^{-2})\).

In each core use a cutoff \(\chi\) that vanishes within distance \(\rho\) of the boundary or either tip and outside the core, and is one away from a \(2\rho\) buffer. Its gradient has size \(O(1/\rho)\); if the whole core is thin, the good interior may be empty. In a local positively oriented coordinate triple \((x,y,t)\), form the admissible trials
\[
 \widetilde F=F_\rho+\nabla(\chi\Psi(F_\rho)_t),\qquad
 \widetilde J=J_\rho+\nabla\times[
          \chi\Phi((J_\rho)_y,-(J_\rho)_x,0)] .
\]
Sum the corrections over the disjoint cores; zero extensions are Sobolev admissible because of the cutoffs. These fields have the original means, and \(\widetilde J\) is exactly divergence free. Up to \(L^2\) remainders \(O(\eta^{-2}h\rho^{-3})\), in the good part the primal axial component is multiplied by \(a_H/a_h\) (transverse remains unchanged); the dual transverse components are multiplied by \(a_h/\bar a\) (axial remains unchanged). This follows by differentiating only the scalar primitives in the leading term; cutoff and smoothed field derivatives give the remainders. The leading norms are bounded by \(C\eta^{-2}\), while the leading energy weight for either trial is at most \(\eta^{-1}\). Consequently their energy error due to the remainders is at most \(C\eta^{-5}(h\rho^{-3}+h^2\rho^{-6})\). The same constants control any interpolation on the boundary strip, giving cost at most \(C\eta^{-5}\rho^\beta\) there.

For the good core use the leading expressions
\[
 a_h |(F_\rho)_\perp|^2 + (a_H^2/a_h)|(F_\rho)_t|^2,\quad
 (a_h/\bar a^2)|(J_\rho)_\perp|^2+a_h^{-1}|(J_\rho)_t|^2 .
\]
Their fast averages are exactly the comparison primal/dual densities. To bound their integrals minus the average, insert a cutoff of the above type to ignore an \(O(\rho)\) strip, charge that strip again by Hölder, and integrate by parts in \(t\). The zero-period-mean coefficients after subtracting the averages are \(O(\eta^{-2})\) and their primitives \(O(\eta^{-2}h\rho^{-2})\). The \(L^1\) derivative cost for the cutoff times each squared field component is \(O(\eta^{-2}/\rho)\). This gives \(C\eta^{-4}h\rho^{-3}\) for the good-region oscillatory term. Integrations are in fixed Cartesian volumes with cutoff near every interface and tip; the conical cross section is not treated as if independent of \(t\).

The primal trial bounds the fine energy above. The dual trial bounds it below by \(2e\cdot\langle\widetilde J\rangle-\int a_h^{-1}|\widetilde J|^2\), with the actual nominal coefficient outside the cores. The comparison flux attains its dual maximum, and its mean was preserved. Combining both inequalities,
\[
 |e^\top(K_n-K_A)e|\le C\eta^{-5}
       \bigl(\rho^\beta+h\rho^{-3}+h^2\rho^{-6}\bigr).
\]
Take \(\rho=h^{1/(3+\beta)}\) for asymptotically small \(h\); absorb the finitely bounded remaining range by adjusting \(C\). This gives the claimed norm bound. There is no division by core area, so uniformity in \(\lambda\) does not require mollification lengths smaller than the thinnest core.

## Applied joint regime

Use the preceding axial comparison's \(\eta=\lambda=e^{-T}\), \(f=T^{-1/3}\), and choose any integer \(n\) with \(\log n\ge T^2 e^T\). Then \(C\eta^{-5}n^{-\gamma(\eta)}=o(T^{-N})\) for every fixed \(N\), because \(\gamma(\eta)\ge c\eta\). In particular the fine-layer tensor differs from the comparison by \(o(f/T)\), small even on the coarse-layout scale. Hence the divergent fine/coarse ratio of [the axial layering theorem](axial-layer.md) is also achieved by an explicit finite-layer sequence. The chosen pitch is extremely small and is not claimed to be necessary. The phase-volume identity of the original volume coordinate is exact for every integer \(n\). Any imposed attainable minimum layer thickness is a different problem.

The accompanying script checks the exact mixture averages, the taper primitive bound at a small explicit case and the exponent balance. It does not compute the effective tensor or supply the constant \(C_4\).
