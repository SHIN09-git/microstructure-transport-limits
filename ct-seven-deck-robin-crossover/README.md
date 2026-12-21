# Finite reactive pore walls: the Robin surface-rate crossover after exact seven-point matching

Research draft, author-side checked. For the same eight-slot geometry, there exist separated 67%-solid sphere packs with connected voids and exactly identical oriented phase statistics through seven points, yet different mean survival for ordinary **Robin surface absorption**, including a finite fixed wall reaction coefficient. Every sphere in both specimens has the same physical Robin coefficient alpha, not a change of chemistry between specimens. Let delta be the spacing of candidate sites in a local eight-sphere row, eps the varied sphere radius, D_0 the molecular diffusivity, and b=alpha eps/D_0. At any alpha>=alpha_min>0, uniformly on a fixed compact positive-real Laplace window, the response difference is positive for A minus B and comparable to
\[
 \left[D_0\varepsilon\,{b\over 1+b}\right]^8 \delta^{-7}.
\]
First take delta sufficiently small, then eps sufficiently small, with constants depending on the fixed window, D_0 and alpha_min. This gives eps^16 for fixed finite alpha, eps^8 for fixed positive b or larger, and is consistent with the [separate hard Dirichlet result](../ct-seven-deck-hard-trap-mean/README.md). It does not cover alpha→0 with eps, manufacturing, the asymptotic lowest Robin eigenvalue, or experimental catalyst conversion.

## Reference medium with the same Robin law

Retain the coded center catalog and its exact first-seven-word comparison from the [sphere parent](../ct-spherical-seven-deck-67pct/README.md). The same active-sphere counts and the one-versus-zero full local row ensure the same anchor for the eighth chain. Use M a large multiple of five, delta=1/(6M). To obtain uniform reference estimates for finite Robin absorption, choose the common background explicitly from a conventional FCC array of side delta (four sites per cube), with sphere radius at most .35 delta. The coordinate periods delta, 1/30, 1/6 are compatible. Inflating each sphere by factor 201/200 still gives disjoint interior annuli, since the nearest FCC distance is delta/sqrt(2). For large M the clear cylinders of radius 1/200 and the deletion of any old annulus meeting them remove less than 3% of sites: use the cylinder area fraction 180 pi/200² < .015 and count deleting sites in the corresponding expanded cylinders, by lattice cells of diameter O(delta). The untrimmed solid fraction exceeds .71. Thus after the deletions one can continuously reduce the common sphere radius to give .67 solid including the equal varied volume. The common void is connected; the clear neighborhoods of all centers stay a fixed distance from the old boundaries. Choosing sufficiently small eps guarantees inclusion of every varied ball in a clear tube. The ordinary fine-shift invariance and exact continuum word matching survive adding this periodic background as in the parent.

On the reference pore, with Robin alpha on its old spheres, add the spectral parameter s∈[0,S] to −D_0 Delta. There is uniform coercivity from the following elementary extension estimate. Fill each old ball by a scaled H¹ extension from its surrounding disjoint annulus. A fixed bounded annulus extension may be chosen to preserve constants, so after subtracting the shell mean its gradient bound is scale invariant; summing gives uniform whole-torus gradient and H¹ extension bounds. The mass inside the extensions satisfies the scaled trace-Poincaré bound
\[
 \sum_{\rm old\ balls}\|Eu\|_{L^2(B_r)}^2
 \le C \sum_{\rm old\ balls}\bigl(r\|u\|_{L^2(\partial B_r)}^2+r^2\|\nabla Eu\|_{L^2(B_r)}^2\bigr).
\]
Since the old solid fraction is bounded below, control of the mass there and torus Poincaré control the whole mean and hence the fluid mass. The Robin form D_0||∇u||²+alpha||u||²_boundary with alpha>=alpha_min uniformly bounds this mass. This argument also justifies the same estimates when alpha increases.

Let G_s be this reference Green function and u_0=G_s1. On clear neighborhoods u_0 and its derivatives are bounded by interior estimates, and u_0 is bounded below by comparison with a fixed interior Dirichlet ball solution. The kernel at clear centers is free Yukawa plus a uniformly regular remainder near the diagonal, and is uniformly bounded with local derivatives away from it. Here no domain-uniform heat kernel theorem is needed: coercivity and the interior H² bound imply that point evaluation of G_s acting on L² has uniformly bounded norm on the smaller clear tube. By symmetry the kernel with such a source has uniformly bounded L² norm. Subtract the square-integrable free Yukawa singularity inside a clear ball about the source; the difference solves the homogeneous equation. Interior estimates bound it and its derivatives. Off the diagonal the same argument uses no singular term. Mixed derivative bounds follow by homogeneous elliptic regularity in both variables on smaller clear neighborhoods. These constructions respect the common fine-shift invariance.

## Isolated Robin sphere, with its actual source term

Consider a varied sphere and let f be the exterior solution's boundary value. Extend into the sphere by solving (−D_0 Delta+s)u=1 with boundary f. Write its interior derivative in the radial outward direction as Lambda_in f+psi_s', where psi_s is the zero-boundary interior source solution. The exterior Robin derivative is alpha f/D_0 (the exterior-fluid outward normal is the opposite radial direction). In unit-angular charge coordinates the surface source in the global extension is thus
\[
 \nu=\varepsilon^2\big[(\alpha-D_0\Lambda_{\rm in})f
                    -D_0\psi_s'\big].
\]
The extension is u_0−G_s nu, so f=f_0−mathcal S nu with f_0=u_0 at these boundaries. The known source term eps² D_0 psi_s' is constant with size O(eps³). The old boundaries remain Robin and this representation is entirely inside the same reference pore.

Split mathcal S=S_Y+T, where S_Y is the exact isolated diagonal free Yukawa layer and T contains regular self kernels and all interball links. With M_\varepsilon=eps²(alpha−D_0 Lambda_in) define
\[
 K=(I+M_\varepsilon S_Y)^{-1},\qquad P=K M_\varepsilon .
\]
They are diagonal in spherical harmonics. Let Lambda_out be the radial exterior DtN for the decaying Yukawa solution in free space. The flux-jump identity gives S_Y^-1=eps²D_0(Lambda_in−Lambda_out), so K's harmonic eigenvalues are (Lambda_in−Lambda_out)/(alpha/D_0−Lambda_out). Exterior modes satisfy (l+1)/eps≤−Lambda_{out,l}≤(l+1)/eps+sqrt(s/D_0): use the finite polynomial times the decaying exponential for the spherical Yukawa radial function, or the harmonic comparison for the lower bound and the positive polynomial for the upper. Interior modes satisfy l/eps≤Lambda_{in,l}≤l/eps+ s eps/[D_0(2l+3)], by minimization against the free harmonic solid mode. Thus K is uniformly bounded and P has H^{1/2}->H^{-1/2} norm O(eps), including uniformly as alpha grows. On constants the eigenvalue tau_s of P is exactly
\[
 \tau_s=D_0\varepsilon\,\frac{b-h}{1+(b-h)y},\qquad
 h=z\coth z-1,\quad y=(1-e^{-2z})/(2z),\quad z=\varepsilon\sqrt{s/D_0}.
\]
The continuous values at s=0 are h=0, y=1. As h=O(eps²), b>=c eps gives positive tau_s comparable uniformly to D_0 eps b/(1+b), and in particular tau_s>=c' eps². The physical point monopole carries the common factor 4 pi from angular integration, which does not affect the rate or sign.

## Eight weighted scattering sites

Decompose angular functions into constants and mean-zero parts. Let U be 1 on constants and eps times the identity on the mean-zero subspace. Smoothness of the regular reference kernels gives
\[
 T=U\widetilde T U,\qquad f_0=U F ,
\]
with F and tilde T uniformly bounded at fixed M in the scaled surface Sobolev spaces. For the mixed constant/deviation blocks, subtract the relevant angular average and use one bounded derivative to gain eps; for the deviation/deviation block, subtract in both variables to gain eps². Clear-region Green bounds from the previous section apply also to diagonal regular terms. The weighted isolated map \(\widetilde P=UPU\) has constant eigenvalue tau_s and mean-zero norm O(eps³); thus it has size O(tau_s), while the mean-zero piece is o(tau_s). The transformed charge, with a constant source vector H of size O(eps³) per ball, obeys
\[
 U\nu=(I+\widetilde P\widetilde T)^{-1}(\widetilde P F+H).
\]
This is a convergent Neumann chain expansion at fixed M and small eps.

For the main term <f_0,nu>, every assignment with at most seven distinct labels cancels by the center deck, including actual angular kernels and their repeated-label blocks. For exactly eight scattering vertices and distinct labels the first part of the chain is the product of eight monopoles, seven center-to-center Green functions and two endpoint reference values. Every replacement by a mean-zero block or smooth angular correction is o_M(tau_s^8). The only all-local eight set is in A. Its positive Newton paths contribute a fixed positive order delta^-7, versus O(delta^-6) for any union visiting different macrocells. The finite number and exact locality of these survivors do not vary with M. The sign in the charge term is minus at chain length eight. Additional scattering vertices cost O_M(tau_s^9), and any nonmatched source-chain contribution needs at least seven scattering factors and one O(eps³) source, hence O_M(eps³ tau_s^7)=o_M(tau_s^8). This proves a smaller measured charge for A by order tau_s^8 delta^-7.

Finally the actual pore survival is the integral only over the fluid, not over the interior extensions. The response difference from reference is <f_0,nu> plus the integral of the interior extensions. Spherical symmetry makes this latter term a common source constant plus v_s times each boundary mean, with v_s=O(eps³). Its f_0 part matches by the first deck. In f=f_0−S_Y nu−T nu, the v_s S_Y multiplier on the mean has size O(eps²), so its nonmatching corrections are lower order than the leading charge term. The regular T instead can introduce one additional surface label, so any nonmatched chain uses at least seven scattering maps together with that O(eps³) end factor (or the even smaller source correction). All these terms are o_M(tau_s^8). Fix M sufficiently large before taking eps small; the signed charge difference thus proves the stated positive-real response separation, including mean survival at s=0. Normalizing by the common fluid fraction changes only a constant.

The exact checker records the FCC collar geometry, the zero-frequency monopole and the resulting radius powers. It is not a finite-element, experimental or instrument validation. The proof concerns surface reaction with positive rate; sending alpha to zero together with the radius can make polarization and source-exclusion terms competitive and is outside this statement.

    sha256sum -c SHA256SUMS
    python3 check.py | cmp - replay.txt
