# Separate the low- and high-frequency terminal shifts of a clamped active multilayer particle

Author-side checked analysis and exact synthetic example; no independent review or experiment. Radial continuum, no electrical/contact changes, all layers chemically mobile, positive bounded piecewise-constant mobility and constitutive parameters, perfect radial bonding and permeable concentration interfaces. Mechanical rank-one setup from [the preceding spectrum result](../chemoelastic-active-layer-spectrum/README.md). Use a fixed volume normalization throughout; define the total inflow in those units so the boundary linear functional is b(v)=v(R). There is no independently prescribed concentration value at internal interfaces: chemical potential and flux match.

## Exact all-positive-real-frequency identity

Write H for the *full* free chemical Hessian including the mean, and H_τ=H+τ f⊗f for a clamp, τ≥0; no projection here. H and H_τ are bounded and coercive on radial L². Let M be the nonnegative mobility form on radial H¹, whose nullspace consists of constants. For p>0 the chemical potential from unit total flux solves L_τ(p)μ=b as a form equation, L_τ=p H_τ^−1+M. It is coercive on H¹. The transfer Z_τ=b(L_τ^−1 b). Let w=H^−1 f, d=⟨f,w⟩ and γ=τ/(1+τ d). Twice applying the rank-one inverse formula gives

    Z_τ−Z_0 = γ p [b(L_0^−1 w)]²/[1−γ p ⟨w,L_0^−1 w⟩].

The denominator is at least 1/(1+τ d) as L_0≥pH^−1 in the form sense, so the shift is nonnegative for real p>0. This is an identity for real positive Laplace p, not an ordering of complex impedance.

## Endpoints use different information

Let y_p=p L_0^−1 w. It satisfies H^−1 y_p+p^−1 M y_p=H^−1 f. It minimizes ||y−f||²_(H^−1)+p^−1 mobility_energy(y). For p→∞, density of radial H¹ in L² and a fixed smooth approximant before taking p large give y_p→f strongly in L². To transfer this to the boundary trace, note H^−1 is local multiplication by 1/L_i plus a correction constant in each layer. Indeed (r²u)'=r²(α_i c+b_i), with α_i=3K_iβ_i/(K_i+4G_i/3) and traction=(K_i+4G_i/3)b_i−4G_i u/r; matching displacement and traction makes b_i depend only on layer masses. The chemical Hessian multiplies by L_i on the invariant complement of layer constants and has a finite positive matrix on layer constants, giving the claimed inverse shape. Thus in any fixed collar inside the outermost layer, y_p−a_p solves v''+2v'/r=(p/(mobility_outer L_outer))v and v'(R)=0, with a_p→f_outer by the strong L² limit and layer-constant correction. If κ²=p/(mobility_outer L_outer), then r v(r)=v(R)[R cosh κ(R−r)−κ^−1 sinh κ(R−r)]. For κ≥2/R its magnitude is ≥R |v(R)|/2 throughout the collar. Strong L² convergence therefore gives y_p(R)→f_outer. In the identity above, ⟨w,y_p⟩→d, so

    lim_{p→∞} p(Z_τ−Z_0) = τ f_outer² .

For p→0, coercivity in L² and the energy estimate give ||∇y_p||²=O(p). Poincaré and trace convergence give a constant limit m=⟨1,H^−1 f⟩/⟨1,H^−1 1⟩, determined by testing the equation against 1. Let e=⟨1,H^−1 f⟩²/⟨1,H^−1 1⟩. Then

    lim_{p→0} p(Z_τ−Z_0) = γ m²/(1−γ e).

In uniform active material f constant, both endpoints agree and indeed the shift is pure 1/p. The endpoints need not agree in a composite; no claim that agreement forces homogeneous f.

## Exact two-layer counterexample to “the clamp only shifts a 1/p term”

Take uniform elastic moduli K=2,G=3, two chemically mobile layers of equal volume with eigenstrain β=1 inner and β=0 outer, and choose χ=L−12β² with L=30. Work with normalized volume, f=β and the spring coefficient absorbed into τ so that s=kR=6 gives τ=9, as in the uniform-modulus formula in the previous note. Then Hc=30c−12β mean(βc), and on the two layer constants H is diag(24,30). Accordingly m=5/9, d=1/48, e=5/432 and γ=144/19, yielding a low-frequency coefficient 100/39 but a high-frequency coefficient zero because the outer layer has f_outer=0. This is a terminal signature even though homogeneous-core arguments would predict only a constant multiple of 1/p. Dimensional transfer depends on the stated flux normalization. This is not a claim that an observed electrochemical arc can be uniquely classified without model and contact controls. Run python3 check.py and compare stdout with replay.txt.
