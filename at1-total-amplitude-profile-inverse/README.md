# Three total amplitude profiles identify a laminated AT1 toughness weight

Research note, author checked, not peer reviewed. The damage-only AT1 crack density uses a linear rather than quadratic damage term; in homogeneous one dimension it has a compact quadratic profile (see the phase-field conventions in [Schmidt et al., glass plates and laminates](https://doi.org/10.3390/ma13225153)). We study a periodic, positive C¹ weight a on a registered line, with known fixed λ>0 and the unnormalized total action
```
J(s,H) = inf_(u≥0, u(s)=H) ∫_R a(x)[λ u'(x)²+u(x)/λ] dx,
```
for pin height H>0. Multiplying the action by an adopted AT1 normalization only rescales the readout; no elastic displacement, history constitutive law, or propagating crack test is included.

At **one prescribed positive height** H_0, the three full total profiles
```
J(·,H_0),   J_H(·,H_0),   J_HH(·,H_0)
```
determine the entire registered weight a uniquely. In particular, exact total scans over any open height interval suffice, even if it is bounded away from zero. Heights are amplitudes of this mathematical pinned damage term; the theorem does not assume a practical apparatus can produce the required derivatives. On a fixed bounded positive prior with a uniform C¹ bound, comparison of two admissible models is Lipschitz in the norm of their observation discrepancies using up to two spatial derivatives of J, one of J_H, and just the values of J_HH. This is a differentiated-data bound, not an optimal raw scan noise theorem.

## 1. Compact supports and their oriented boundary fluxes

For the right minimizer, the unique support tip b>s is specified by
```
H = (1/(2λ²)) ∫_s^b dr/a(r) ∫_r^b a(t)dt.
```
The same double integral with s replaced by x∈[s,b] defines u(x); set it to zero beyond b. The integral is strictly increasing in b starting at zero and comparable to (b−s)²/λ² by the coefficient bounds. The profile has zero derivative and value at b, solves `2λ(a u')'=a/λ` on (s,b), and is nonnegative. It minimizes the convex half action because its interior first variation vanishes at fixed pin height, the tip flux is zero, and on the exterior any admissible competitor has nonnegative linear variation; strict convexity of the gradient with the fixed point trace gives uniqueness. The left support has the corresponding reflected construction.

Write z_R=−λ a(s)u'_+(s) and z_L=+λ a(s)u'_−(s) for positive inward-oriented impedances, and abbreviate w=z_L+z_R, d=z_L−z_R. From the right support representation,
```
z_R=(1/(2λ))∫_s^b a(t)dt,     (z_R)_H=λ/∫_s^b a(t)^(-1)dt >0,
(z_R)_s= −a/(2λ)+z_R (z_R)_H/(λ a).
```
For example b_H follows by differentiating the height integral in its upper limit; differentiating the same integral in s at fixed b gives −z_R/(λa), then use the implicit derivative b_s with H fixed. The left equation is `(z_L)_s=a/(2λ)−z_L(z_L)_H/(λa)`. At a fixed height interval bounded away from zero, the tips stay a controlled positive distance from the pin, and both fluxes and their H-derivatives are bounded above and below by positive constants depending on that interval, λ, and the coefficient bounds.

The total envelope identities are
```
J_H=2w,   J_s=(z_R²−z_L²)/(λ a)=−d w/(λ a).
```
The first is the endpoint variation with respect to prescribed pin height. For the second move the pin using a spatially shifted half-line coordinate; the right envelope contributes the local Hamiltonian `a(λu'^2−u/λ)` at s, while the left contributes its negative. Equivalently on either interior segment the derivative of that Hamiltonian in x is `−a'(λu'^2+u/λ)`, and it vanishes at the free tip. The rest of the boundary terms cancel or vanish, because the two sides both have u(s)=H and both free tips have zero flux and damage.

## 2. A scalar linear equation without division at flat pins

At H_0 put `g=−J_s/w`. All the profiles w,w_H,g,g_s,g_H are obtained from the three prescribed curves and the indicated spatial derivatives. In particular `(J_s)_H=(J_H)_s`. The envelope identity gives d=λ a g, including flat locations where g may be zero, and the oriented equations give
```
d_s=a/λ − (w w_H+d d_H)/(2λ a).
```
Set Q=a² and eliminate d,d_H, noting a does not depend on H:
```
b Q' + K Q = S,
b=λ² g/2,
K=λ²(g_s+g g_H/2)−1,
S=−w w_H/2 < 0.
```
Neither the derivation nor use of this equation divides by g, so it remains valid at every flat pin. If two positive periodic C¹ Q solve it, form their ratio ρ=Q_1/Q_2. Their equations give `b Q_2 ρ'=S(1−ρ)`. At maximum and minimum of ρ the left side vanishes, while S never vanishes. Therefore both extrema are one and Q is unique, giving a as its positive square root. This is an inverse uniqueness theorem on exact admissible data; it does not claim arbitrary three curves produce admissible coefficients.

For differentiated-noise stability, compare two exact admissible models fitting close profiles. Apply the same ratio computation now with differing b,K,S. At either extremum,
```
S_1 = ρ [S_2 + (b_1−b_2) Q_2' + (K_1−K_2)Q_2].
```
Use a fixed positive lower bound for |S_2|, the uniform prior bounds on Q_i,Q_i', and the bound for ρ. This bounds ∥ρ−1∥∞ by a constant times the supremum errors in S,K,b. The displayed formulas for those quantities use only the stated observation norm and uniform positive denominators w. All known coefficients in the product comparisons are bounded under the C¹ prior, as follows from the explicit support integrals, the oriented equations, and the envelope identities. The resulting bound propagates to a bounded positive square root. A raw amplitude or spatial discretization may amplify derivative errors and is not covered by this last conclusion.

## Replay

Run `python3 check.py | cmp - replay.txt`. The rational checks verify flux normalization in the homogeneous example and the coefficient elimination on generated positive local inputs. The comparison proof applies to continuum profiles and does not claim a physical inverse measurement has already been performed.
