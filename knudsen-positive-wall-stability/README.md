# A positive boundary certificate for diffuse Knudsen transport

**Author-self-checked analysis; no independent review or instrument validation.** Consider two bounded three-dimensional chambers with \(C^2\) boundaries of reach at least \(\rho>0\), whose walls are registered by one oriented normal graph \(F(x)=x+h(x)n_A(x)\). Suppose the two inlet/outlet labels correspond under \(F\), and one has certified
\[
 \|h\|_\infty\le \rho\varepsilon,\qquad
 \|\nabla_{\partial A}h\|_\infty\le\eta.
\]
For the true Lambert diffuse-reflection **capacity** \(G\) between those marked ports,
\[
                  |G_A-G_B|\le C\,|\partial A|(\varepsilon+\eta)
                  \tag{1}
\]
with a universal constant for sufficiently small dimensionless \(\varepsilon,\eta\). In particular the coefficient does not increase with the number of collision histories, ports of small absolute area, or an a priori degree of nonconvexity. This is an additive bound on capacity divided by total wall area, not a uniform relative error on tiny port transmission. It requires the *whole* registered wall, a common independently known reach bound and matching port labels, not an unregistered amount of porosity or a few measured local histories. The present formulation is for smooth compact chambers with marked boundary ports, not for actual manufacturing or a raw voxel wall.

In the earlier [finite-history ambiguity result](../knudsen-finite-flight-histories/README.md), the examples did not come with a common nondegenerate registration guarantee. The stable and unstable statements therefore concern different information. The cosine collision kernel and reversible conductance are classical [Comets–Popov–Schütz–Vachkovskaia](https://arxiv.org/abs/1004.1206); tangent-angle/metric comparisons for positive reach are standard [Boissonnat–Lieutier–Wintraecken](https://doi.org/10.1007/s41468-019-00029-8). The proof below controls an additional difficulty: nonlocal visibility can flip even for a small normal-graph perturbation. It is not legitimate to silently differentiate a fixed visibility indicator.

## 1. Energy and basic geometry

Normalize \(\rho=1\), write \(\Sigma=\partial A\), \(S=|\Sigma|\), and use inward normals. The normal graph means that the proper sides agree outside the \(\varepsilon\)-tube; this is part of the registration hypothesis. For a pair of visible points, the collision measure density is \(K(x,y)=a_xa_y/(\pi |y-x|^2)\), with \(a_x=(n_x\cdot v)_+\), \(a_y=(-n_y\cdot v)_+\), \(v=(y-x)/|y-x|\). Its row mass is one and it is symmetric; cut-and-port conductance has the usual Dirichlet minimum \(\frac12\iint (u(x)-u(y))^2K(x,y)\,d\sigma_xd\sigma_y\) with port values zero and one. Clamping to \([0,1]\) is harmless. Pulled back to \(\Sigma\), the second collision density is \(W_B(x,y)=J_F(x)J_F(y)K_B(Fx,Fy)\). Thus
\[
 |G_A-G_B|\le \tfrac12 \iint |K_A-W_B|\,d\sigma_xd\sigma_y .
 \tag{2}
\]
This holds with possible disconnected subdomains too, because it only uses the two infima over admissible trial functions. When both ports have nonzero area, single-inlet cosine launch transmission is \(G/|I|\); converting (1) adds the explicit ratio \(S/|I|\) and the small port-area Jacobian error.

Normal graph differentiation gives \(J_F=1+O(\varepsilon+\eta^2)\) and the normal difference is \(O(\eta)\), from tangential derivative \((I+hDn_A)v+(\nabla h\cdot v)n_A\). For pairs at distance at most \(1/4\) the intrinsic length is at most \(2|x-y|\) by the reach metric estimate (apply it on the same boundary component; closer distinct components would violate reach). Hence \((F-\mathrm{id})(y)-(F-\mathrm{id})(x)=O((\varepsilon+\eta)|y-x|)\). The same relative bound for far pairs follows from the absolute \(2\varepsilon\) displacement bound. In particular all directions and relative lengths change by \(O(\varepsilon+\eta)\).

The standard rolling-ball condition gives \(|n_x\cdot(y-x)|\le |y-x|^2/2\) for the same surface. The surface area in a ball of radius \(s\le1/4\) is \(O(s^2)\): its normal tube of halfwidth \(s\) is embedded, lies in the concentric ball of radius \(2s\), and has volume at least \(2s(1-s)^2\) times the area of that patch. The signed distance has Hessian norm at most 2 on \(|d|\le1/4\) by the normal coordinates and principal-curvature bound 1. These facts hold separately in A and B.

## 2. Common-visible pairs: no distant-pair area penalty

For pairs visible in both shapes, subtract the bare geometric factors using ordinary product difference. Write \(r=|x-y|\), \(r'=|Fx-Fy|\); primes denote the corresponding incidence factors in B. Apart from \(1/\pi\), the integrable pointwise error is bounded by a constant times
\[
 (\varepsilon+\eta)\frac{a_y+a_x'}{r^2}
          +(\varepsilon+\eta)\frac{a_x' a_y'}{(r')^2}.
\]
The solid-angle projection from a fixed endpoint \(x\) sends the visible integration measure to \(a_y\,d\sigma_y/r^2\), with at most one preimage for each direction (the first collision). Its mass is at most \(2\pi\). The analogous \(a_x'\) term is handled with the other endpoint fixed in B, relative length comparison and Jacobian. The final term uses row mass one. These estimates charge the shared-visible difference \(O(S(\varepsilon+\eta))\), rather than a crude all-pairs bound proportional to \(S^2\). Including the Jacobians costs \(O(S(\varepsilon+\eta^2))\) by the same row measure.

## 3. Visibility flips are small because they require grazing an offset wall

It suffices to bound the A-kernel measure of flights visible in A but not in B after moving endpoints. Do the reverse separately with B as the true wall (the same geometric estimates hold for the inverse correspondence, and the signed phase agreement is symmetric).

Let \(s_0=10\sqrt{\varepsilon}\) and first discard flights of length \(r\le100\sqrt{\varepsilon}\). For small \(\varepsilon\), the rolling-ball kernel bound and local area estimate give them total measure \(O(S\varepsilon)\). Next discard flights whose true starting or terminal incidence cosine is at most \(\theta=C_0(\sqrt\varepsilon+\eta)\), where one large numerical \(C_0\) is fixed. The Lambert-weighted angular mass at either end is \(O(\theta^2)\) and reversibility permits the same bound at arrival. Thus the discarded measure is \(O(S(\varepsilon+\eta^2))\).

For an undiscarded flight, the first and last arclength-\(s_0\) intervals in A are inward, and their trimmed ends have signed depth exceeding \(4\varepsilon\). Indeed signed distance satisfies \(d(x+s v)\ge s(n_x\cdot v)-s^2\) as long as those points remain within the tubular region, which is automatic for these small lengths even when the path is evaluated outside. Choose \(C_0\) sufficiently large. Its paired B-segment also stays inside B near each endpoint through the **same fractional trim** \(s_0/r\), since its incidence cosines change by \(O(\varepsilon+\eta)\) and its normalized endpoint lengths are \(s_0(1+O(\varepsilon+\eta))\). If it is blocked at some remaining intermediate point, the corresponding A-segment point has A-depth at most \(2\varepsilon\): the paired point moved by at most \(\varepsilon\), and the known normal graph agrees in phase outside its \(\varepsilon\)-band. Hence the A-flight re-enters the inner parallel surface \(d_A=4\varepsilon\) before that point, with nonpositive depth derivative and at least \(s_0\) remaining arclength before its true last endpoint. A decreasing derivative of magnitude \(a>8\sqrt\varepsilon\) at this re-entry is impossible: at further distance \(8\varepsilon/a\le\sqrt{\varepsilon}\), the signed-distance Taylor estimate yields \(d_A\le4\varepsilon-8\varepsilon+\varepsilon<0\). This would already be a wall hit, contradicting true visibility. The re-entry is therefore confined to grazing incidence on the inner offset surface, \(|v\cdot n_{\rm offset}|\le8\sqrt\varepsilon\).

Map each remaining lost flight to one of these crossings on the inner offset surface. For fixed direction the projection Jacobian sends true wall emission \(d\sigma(\omega\cdot n_x)_+d\omega/\pi\) to \(|\omega\cdot n_\mathrm{offset}|d\sigma_\mathrm{offset}d\omega/\pi\). This selected crossing map is injective for actual flights because reversing its direction finds its unique immediately preceding physical wall. Multiple offset crossings on a flight create no overcount (one is chosen). The offset area is \(O(S)\), and the grazing angular weight is \(O(\varepsilon)\). Hence the unaccounted lost measure is \(O(S\varepsilon)\). The symmetric gain bound uses B. Together with the common-visible part and (2) this proves (1). The cases \(\varepsilon=0\) and equal surfaces are immediate. Scaling back restores capacity and area in the same length-squared units and leaves the dimensionless \(\varepsilon,\eta\) unchanged.

If registration moves the port labels imperfectly, add an independently certified boundary-area term: on one fixed wall, changing the two marked sets from \((I,O)\) to \((I',O')\) changes capacity by at most the area of \((I\triangle I')\cup(O\triangle O')\). Take a \([0,1]\)-clamped nearly minimizing old potential and reset it to the new boundary values only on the changed set. Only pairs touching that set can gain energy, and their total contribution to the symmetrized energy gain is at most its area by kernel row mass. Reverse the port choices for the other inequality. This additive fact is for capacities, not relative probability at arbitrarily small inlet area.

## 4. Sharper calibration for perturbations of a spherical chamber

For a radius-\(R\) ball the collision kernel is constant \(1/(4\pi R^2)\) on its boundary. For inlet and outlet surface fractions \(a,b>0\), the wall committor is \(b/(a+b)\), giving \(G=4\pi R^2\,ab/(a+b)\) and \(\alpha=b/(a+b)\). This is exact for arbitrary marked port shapes on the sphere, not a thin-hole approximation.

For a radial \(C^2\) boundary \(F(\omega)=R(1+f(\omega))\omega\) with \(\|f\|_{C^2(\mathbb S^2)}\le\delta\ll1\), the sphere port mapping yields the same conductance and transmission to **relative** \(1+O(\delta)\), uniformly even for very small positive port fractions. Indeed along any unit-speed great circle \(\gamma\) of length \(t\le\pi\), compare the inward-normal chord numerator \(n_B(F\gamma(0))\cdot(F\gamma(t)-F\gamma(0))\) to \(R(1-\cos t)\). They and their first derivatives agree at zero, and the second derivatives differ by \(O(R\delta)\). Since \(1-\cos t\ge 2t^2/\pi^2\), the two numerators have relative error \(O(\delta)\) uniformly off the diagonal. The chord length and area factors likewise have uniform relative errors \(O(\delta)\). The radial graph has strictly positive curvature for small \(\delta\) and is convex; alternatively the positive estimate gives a strict inward supporting halfspace at every wall point, which is enough after intersecting these halfspaces. All pair chords are visible, so the pulled-back kernel is \(1+O(\delta)\) times its spherical value pointwise, and the same multiplicative bounds pass through the Dirichlet variational minimum. Port area changes by the same factor. This special stronger statement assumes uniform second-derivative control, not merely a reach and normal-graph height bound.

Run `python3 verify.py | cmp - REPLAY.txt` for the exact spherical capacity checks and useful fraction identities; the analytic proof, not the tests, establishes geometry and stability.
