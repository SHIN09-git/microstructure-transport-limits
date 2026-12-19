# Thin periodic pores: near-maximal axial flow suppresses transverse flow

**Author-self-checked analytic research note; not independently reviewed.** Consider effective no-slip Stokes permeability \(K\) in a cubic periodic cell of side \(L\), with connectedness unrestricted. Normalize \(L=1\) and viscosity to one below. Write \(k_i=e_i^TKe_i\); this is the response along \(i\) to forcing along \(i\), with no constraint on the other components of mean flow. For \(0<\phi\le1/\pi\), let
\[
       \delta=1-\frac{8\pi k_x}{\phi^2}.
\]
There is a universal finite \(C\) (not optimized) such that
\[
       \max(k_y,k_z)\le C\,\phi^2(\delta+\phi)^{1/3}.
       \tag{1}
\]
Physical \(k_i\) should all be divided by \(L^2\) in this normalization. In particular, if \(\phi\downarrow0\) and \(k_x\sim\phi^2/(8\pi)\), then \(k_y,k_z=o(\phi^2)\). The isotropic optimum therefore stays strictly below \(1/(8\pi)\) after normalizing by \(\phi^2\) in the small-\(\phi\) limit. This theorem does not identify the sharper isotropic coefficient, bound arbitrary spatial directions beyond the coordinate statement, establish (1) as a sharp power, or give any fabrication tolerance. The argument applies equally in the zero-extended measurable-support variational relaxation and to ordinary classical no-slip pores.

The prerequisite is the [sharp one-axis result](../stokes-axis-shape-optimum/README.md): \(\delta\ge0\), its scalar fixed-flux slice estimate \(E_\perp\ge F^2B(a)\) for slice area \(a\), and the tangent calculation. The earlier fixed-\(\phi\) rigidity does **not** prove (1) since its modulus can depend on \(\phi\); here both porosity and near-optimality vary. For context [Guest–Prévost](https://doi.org/10.1016/j.cma.2006.08.006) study periodic isotropic maximum-permeability geometries by FEM, and [Torquato–Pham](https://arxiv.org/abs/cond-mat/0401131) discuss sharp void bounds incorporating more structural input. This note compares directional response using only volume and near-saturation of one coordinate. It makes no priority or journal-level claim.

## 1. A scalar projection lemma, uniformly as the slice thins

Take a periodic \(H^1(\mathbb T^2)\) scalar \(w\), supported on a measurable section of area \(a\) that is sufficiently small, and \(\int w=1\). Let \(E_s=\int|\nabla w|^2\) and \(\epsilon_s=a^2 E_s/(8\pi)-1\). Let \(\mu\) be the probability measure on the \(y\)-circle obtained by projecting \(|w|/\int |w|\). Given \(b=1/N\) and a small \(p>0\), if no arc of length \(b\) carries \(\mu\)-mass at least \(1-p\), then
\[
        \epsilon_s+C\,a/(bp)^2\ge c\,p^{2/3}
        \qquad(\epsilon_s\le1),
        \tag{2}
\]
for universal constants \(c,C>0\).

To prove this, tile the \(y\)-circle by bins of width \(b\) using a uniform grid shift. The projected normalized section measure and \(\mu\) each give expected mass \(2h/b\) to the union of \(h\)-neighborhoods of grid boundaries. Choose \(h=c_0bp\) and a shift for which the sum of both boundary-neighborhood measures is at most \(\varepsilon p\); choose \(c_0\) sufficiently small in terms of one fixed small \(\varepsilon>0\). Walk consecutive bins until their \(\mu\)-mass first reaches \(p/2\). Each bin has mass at most \(1-p\), so this mass cannot exceed \(1-p/2\); each of the two complementary arcs has \(\mu_i\ge p/2\). A smooth two-function partition \(\xi_1^2+\xi_2^2=1\) can equal the hard arc indicators off the neighborhoods of their shared endpoints, with \(|\xi_i'|\le C/h\). Its cut fields \(\xi_i|w|\) have masses \(F_i\ge\mu_i-\varepsilon p\) and supports of combined area at most \(a(1+\varepsilon p)\). The two-dimensional sharp scalar bound applies individually to each small support. Minimizing \(\sum F_i^2/a_i^2\) at fixed total area gives
\[
 \frac{a^2}{8\pi}\sum_i\int|\nabla(\xi_i|w|)|^2
 \ge \frac{(\sum_i F_i^{2/3})^3}{(1+\varepsilon p)^2}
 \ge 1+c\,p^{2/3}.
\]
For the last step binary concavity puts the minimum at \((p/2,1-p/2)\) or its reverse, and the \(O(\varepsilon p)\) losses cost at most \(C\varepsilon p^{2/3}\) while both masses are bounded below by \(p/4\). The elementary two-term product formula for gradients gives the sum of the two energies as \(\int|\nabla|w||^2+\int |w|^2\sum|\nabla\xi_i|^2\). The latter extra term is at most \(C a E_s/h^2\): indeed for any \(w\) of small support \(a\), use the Fourier split at \(|k|_\infty\le\lfloor(8\sqrt a)^{-1}\rfloor\). Each low frequency has square magnitude \(\le a\|w\|_2^2\), their sum is less than half that norm squared for small \(a\), and high frequencies cost \(\le C a\int|\nabla w|^2\). This proves (2). The localization is of flux rather than of all occupied sites; unvisited pores are not silently discarded.

## 2. Energy near the axial bound controls flux motion in compressed coordinates

Write \(D=\delta+\phi\), \(\tau=D^{1/6}\), take \(p\) and \(b=1/N\) within fixed factors of \(\tau\), and \(M=\tau^{-1}\). It suffices to work for \(D\) small, since the universal one-axis bound for \(y,z\) deals with the rest by increasing \(C\).

Let \(u\) be the minimum energy field at prescribed total \(x\) flux 1; it exists by weak compactness, the Poincaré budget from the positive-volume zero set, and a nonempty admissible class for \(k_x>0\). Let \(A_x(x)\) be the pore area in the \(x\)-section and \(E_s(x)=\int_{\mathbb T^2} |\nabla_{y,z}u_x|^2\). The axial proof gives
\[
 \begin{split}
 E&=\phi^{-2}8\pi/(1-\delta),\\
 \| \nabla u_\perp\|_2^2&\le C\delta\phi^{-2},\\
 \int [E_s(x)-B(A_x(x))]\,dx&\le C\delta\phi^{-2}.
 \end{split}
\]
The integrated excess of \(B(A_x)\) over its tangent at \(\phi\) is also \(\le C\delta\phi^{-2}\). Relative to \(B(\phi)=8\pi/\phi^2\), that excess satisfies \(c\min((t-1)^2,|t-1|)\) as lower bound, \(t=A_x/\phi\): in the disk regime the exact expression is \((t-1)^2(2t+1)/t^2\), while \(A_x\ge1/\pi\) makes \(t\) large and nonnegativity of \(B(A_x)\) against the line \(3-2t\) suffices. Thus except for length \(C\delta/\tau^2\), we have simultaneously \(A_x/\phi=1+O(\tau)\) and \(A_x^2 E_s/(8\pi)=1+O(\tau)\). In particular \(\int|u_x(x,\cdot)|-1=O(\tau)\) on such slices by the same scalar bound and constant signed flux.

Choose a representative such good slice \(x_0\) for \(y\)-localization. It satisfies \(A_x=O(\phi)\) and \(\epsilon_s=O(\tau)\). In (2) the left side is \(O(D^{1/6}+D^{1/3})\) because \(A_x/(bp)^2=O(\phi/D^{2/3})\), whereas \(p^{2/3}\) is of order \(D^{1/9}\). Thus for small enough universal \(D\), all but \(O(\tau)\) of its absolute axial flux lies in a \(y\)-arc of width \(b\). Since the negative part has \(O(\tau)\) integral, its signed localized \(x\)-flux is at least \(1-O(\tau)\).

Let \(A_y(y)\) denote the pore area on a \(y\)-section, \(G=\{y:A_y(y)\le M\phi\}\), and \(Y(y)=|G|^{-1}\int_0^y1_G\), extended by degree one. By volume \(|G^c|\le M^{-1}\), so \(\|Y-\mathrm{id}\|_\infty\le C/M\) and \({\rm Lip}(Y)\le2\). A nonnegative circle bump \(\psi\) bounded by one can equal one on the compressed image of the localized arc and vanish outside a \(C\tau\)-arc with \(\|\psi'\|_\infty\le C/\tau\). Define
\[
 W(x)=\int_{\mathbb T^2}u_x(x,y,z)\psi(Y(y))\,dy\,dz .
\]
The divergence condition gives the weak derivative \(W'(x)=\int u_y\,\psi'(Y)Y'\). At a.e. \(y\in G\), the scalar slice inequality for \(|u_y|\) gives
\[
 \int_{\mathbb T^2}|u_y(x,y,z)|\,dx\,dz
 \le (A_y(y)/\sqrt{8\pi})\,\|\nabla_{x,z} u_y(\cdot,y,\cdot)\|_{L^2};
\]
\(A_y\le M\phi\) is in the small-area regime. Integrating \(W'\) in absolute value, first over \(x\) and then over \(y\), gives \(\|W'\|_1\le C M\sqrt\delta/\tau\le C\tau\). Therefore \(W(x)\ge1-C\tau\) a.e. Base slices can be chosen so the integral represents the absolutely continuous \(W\) for all cutoffs of this form: by Fubini this holds on a common full-measure set first for a countable uniformly dense family of \(\psi\), then for all \(\psi\) by continuity in their uniform norm there (the derivative argument for a fixed \(\psi\) bounds its AC representative). Equivalently use the bounded \(L^2\)-valued trace in \(x\) of \(u_x\in H^1\), which gives the same representatives for every bounded multiplier. No gluing assumption about the pore is used.

## 3. Actual phase volume and every transverse trial

On a good \(x\)-slice the cutoff field \(\tilde w=\psi(Y)u_x\) has integral at least \(1-C\tau\). The support Poincaré bound in §1 gives
\[
 \|\nabla_{y,z}\tilde w\|_2
       \le (1+C\sqrt{\phi}/\tau)\,\|\nabla_{y,z}u_x\|_2
       \le (1+C\tau)\,\sqrt{8\pi}/\phi .
\]
The preimage of the support of \(\psi\) lies in a physical \(y\)-band of length \(C\tau\), because the coordinate compression moves points by \(O(M^{-1})\). Applying the scalar area bound to \(\tilde w\) therefore forces at least \((1-C\tau)\phi\) pore area inside that band for each good \(x\)-slice. The bad \(x\)-slice length is \(O(\delta/\tau^2)=O(\tau)\); integration and volume equality yield at most \(C\tau\phi\) total pore volume outside the band. This is a statement about all phase volume, not only the \(x\)-trial's active support.

For small \(D\) the band's complement has length at least \(1/2\). By Markov a subset of that complement of a fixed positive length has \(y\)-section areas at most \(C\tau\phi\). Every unit-\(y\)-flux admissible field must pass unit signed flux through almost every such section, independent of its location or transverse velocity. Its scalar energy there is at least \(8\pi/(C\tau\phi)^2\) per unit length. This proves \(k_y\le C\tau^2\phi^2\), with \(k_y=0\) immediate if there is no such flux field. The same proof localizes in \(z\) and proves (1). In an isotropic sequence with \(k_x/(\phi^2/(8\pi))\to1\), symmetry would give the same positive scaled limit for \(k_y\), a contradiction. No assertion is made about a finite-\(\phi\) optimizer's topology.

For comparison at small porosity, three disjoint straight round pipes, one in each direction, each using \(\phi/3\), give the exact isotropic value \(\phi^2/(72\pi)\). Choose centers \((y,z)=(0,0)\), \((x,z)=(0,1/2)\), and \((x,y)=(1/2,1/2)\), respectively; for radii \(<1/4\) they are disjoint. In a straight pipe the transverse loads are gradients with a single-valued potential on its section and give zero throughflow, while its axial response is the Poiseuille value. This is an admissible lower example in our unrestricted-volume class, not a proposed optimal connected design. Similarly, two disjoint pipes sharing proportions \(1-f,f\) have \(k_x=(1-f)^2\phi^2/(8\pi)\), \(k_y=f^2\phi^2/(8\pi)\), a lower family of order \(\delta^2\) rather than an optimality argument for the power in (1).

Run `python3 check.py | cmp - REPLAY.txt` for the exact scaling exponents and tangent arithmetical checks. The variational argument above is the proof; the checker is not a substitute for it.
