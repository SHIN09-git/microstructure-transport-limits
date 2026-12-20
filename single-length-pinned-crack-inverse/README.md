# A single-length pinned AT2 crack-energy scan determines a one-dimensional toughness weight

Research note, author checked, not peer reviewed. This concerns the **damage-only** quadratic AT2 surface term on an infinite layered line with a forced fully damaged point, a supplied length, and physical coordinates registered. It does not identify elastic parameters from a fracture experiment, predict crack paths, or treat full displacement-coupled Griffith fracture.

Let a be any bounded measurable positive periodic coefficient with 0<m≤a≤M and normalized period one. For fixed known λ>0 define the ideal pin-position energy
```
E(s) = (1/2) inf_{u∈H¹(R), u(s)=1} ∫_R a(x)[λ u'(x)²+λ^(−1)u(x)²] dx .
```
Here u is the crack/damage profile, with its undegraded normalization at the pin. The whole **registered** function E(s) at this one λ recovers a almost everywhere. No smoothness or nondegenerate extrema assumption is needed. Nevertheless uniform errors in E do not give uniform recovery in L¹ over all bounded positive measurable coefficients: rapid periodic layering can give E within O(N^(-2)) of an exactly constant signal while the coefficient stays a fixed distance away. Thus exact identification is not a general stable measurement result.

## 1. Half-line impedance and exact reconstruction

On each side of s solve the half-line minimization with boundary value 1. Strict convexity and coercivity yield a unique solution. Its restriction lies between zero and one by truncation, and is strictly positive because the first-order system
```
u' = p/(λ a),    p'=a u/λ
```
has unique solutions for bounded measurable coefficients, and an interior zero of a nonnegative solution forces p=0 there. For the right-decaying solution p<0: while u>0, p increases, and any nonnegative p would force a nondecaying tail. It extends positively leftward because p then decreases and the u values increase backwards. The left-decaying solution is obtained similarly. Their restrictions, normalized by their positive value at any pin, solve all the successive half-line minimizations. Both u and p on their minimizing tails are H¹ and tend to zero; integration by parts identifies their half-line energies with the inward boundary impedances below. In particular the positive boundary impedances lie in [m,M] by comparison with the constant-coefficient half-line minimization.

Let z_L be the positive ratio p/u of the left-decaying branch and z_R the positive ratio −p/u of the right-decaying branch. Both are absolutely continuous and periodic by the periodic weight and uniqueness of the minimizing tails. They satisfy a.e.
```
z_L'=(a−z_L²/a)/λ,    z_R'=−(a−z_R²/a)/λ,
E=(z_L+z_R)/2 .
```
Set d=z_L−z_R and f=E'/E. These functions obey
```
f=−d/(λ a),   d'=(2a−(2E²+d²/2)/a)/λ.
```
On any open component where d≠0, f has a fixed opposite sign almost everywhere and is bounded away from zero on compact subsets. Eliminate a in the differential identity: Z=d² satisfies
```
Z' = ( f − 4/(λ² f) ) Z + 4 E² f.
```
The boundary condition Z=0 is at the **left** endpoint for an increasing E component (f>0), and at the **right** for a decreasing one (f<0). The two endpoints are finite for a lifted period because f=d log E/dx has integral zero and the sign components cannot cover the whole line unless d is identically zero. These components can also be read as the positivity sets of continuous ±d; for two admissible coefficients giving the same E, the sign sets must agree: f is proportional a.e. to −d with a factor bounded above and below by positive constants, and continuity of d forces this proportional sign information at all points. For exact data the open sets can thus be found from the sign being locally essentially bounded away from zero.

Uniqueness and the explicit formula do not require an integrable coefficient at the critical endpoints. Write A=f−4/(λ² f). On an increasing component (α,β), for x∈(α,β),
```
Z(x)=4 ∫_α^x E(y)² f(y) exp(∫_y^x A(z) dz) dy .
```
On a decreasing component use
```
Z(x)=−4 ∫_x^β E(y)² f(y) exp(−∫_x^y A(z) dz) dy .
```
To justify both formulas, integrate first from an interior point. In the first case A≤f, in the second −A≤−f, so the corresponding boundary propagator is bounded by the ratio of endpoint E values. The homogeneous term tends to zero with Z at the critical endpoint. The integrals converge by dominated convergence. Now recover `a= sqrt(Z)/(λ |f|)` a.e. on the components. On the complement d=0, its absolutely continuous derivative is zero almost everywhere on that level set. The d equation gives a=E there. In particular this also covers a constant E and intervals or more complicated sets of flat data.

## 2. Monodromy and instability without a spatial prior

Written as a two-component first-order linear system, the scaled-period transfer matrix at pin s has determinant one (trace-zero generator) and strictly positive off-diagonal entries. Let P_s have trace T_0>2 and p_12>0. Its eigenvalues are the two positive Floquet multipliers, one >1 and one <1. For the left and right decaying branches, their ratios p/u at s are `(ρ_±−(P_s)11)/p_12`, respectively; subtracting yields the exact identity
```
E(s)=sqrt(T_0²−4)/(2 p_12).
```
The trace does not change as the periodic starting point varies, because the corresponding transfers are conjugate.

Take any nonconstant bounded positive weight a_*(x) of period one and set a_N(x)=a_*(Nx) for integers N. Rescale one small period to length one. Its generator is ε[[0,1/a_*],[a_*,0]], with ε=(λ N)^(-1). The ordered-integral expansion of the monodromy, uniform in the pin, gives
```
p_12=ε〈a_*^(-1)〉+O(ε³),
T_0 = 2+ε²〈a_*〉〈a_*^(-1)〉+O(ε⁴).
```
Products of an odd number of off-diagonal generators are off-diagonal, which proves the omitted orders; the trace of the second iterated integral is the product of those means by exchanging the two order variables for one of its terms. Bounds on the generator give uniform factorial remainder bounds. Inserting in the identity yields
```
E_(a_N)(s) = sqrt(〈a_*〉/〈a_*^(-1)〉)+O(N^(−2)).
```
A constant weight equal to this effective value gives exactly the constant signal, whereas the a_N stay a fixed positive L¹ distance from that constant. The comparison needs the full pinned signal, not just its minimum; hence even registration does not restore stable recovery without suitable priors.

## Sources, model scope and replay

- [Effective fracture toughness in phase-field models for interface fracture](https://www.sciencedirect.com/science/article/pii/S0013794425007477) writes the pinned one-dimensional damage profile with a prescribed weak interface and flux/transmission matching; that is forward modeling, whereas here the input is the full spatial curve of prescribed pin energies and the unknown is the weight. It does not certify that such a curve is experimentally obtainable.
- [Gel'fand–Dikii-type diagonal resolvent identities discussed by Feinberg and Zee](https://arxiv.org/abs/cond-mat/9603173), Appendix B, and [Eckhardt et al., inverse Sturm–Liouville theory](https://radon.mat.univie.ac.at/~gerald/ftp/articles/DistInverse.pdf), section on impedance form, give mathematical context. This result uses spatial diagonal data at a single length, not a Weyl function or full spectral measurements; the proof above is self-contained.
- Run `python3 check.py | cmp - replay.txt`. The numerical check verifies the exact transfer formula in a two-layer example and verifies convergence of the fast-layer probe with its predicted leading scale. It is a regression on a synthetic model, not a proof of stability.
