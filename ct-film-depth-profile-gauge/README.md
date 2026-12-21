# Depth-profile blindness in a reactive film with known normal conductivity

Research draft, author-side checked. Once coefficients can vary through thickness, the finite-parameter calibration of the [constant film](../ct-reactive-film-finite-backing-stability/README.md) is no longer a general profile theorem. Here distinct smooth positive depth profiles have **identical full tangential and temporal admittances**, with the normal conductivity known and constant, the physical thickness and backing fixed, and the full totals of tangent conductivity, reaction and storage given exactly. The ambiguity persists with nonconstant transformed storage, so it is not an artifact of depending only on one combined frequency coordinate. This is an exact inverse-model obstruction, not a claim about a measured coating.

## Exact invariant

In physical depth t in [0,1] consider
\[
 -(a v')'+(\mu+\lambda b+s c)v=0,\quad v(0)=1,\quad
 a(1)v'(1)+H v(1)=0,\qquad Y(\lambda,s)=-a(0)v'(0).
\]
All depth coefficients are positive and sufficiently smooth, H can be nonnegative finite or the ideal zero-value back, and the data are taken for lambda,s≥0. Physical units are fixed (the interval is the fixed physical depth after a predetermined normalization). The canonical coordinate and field are
\[
 y(t)=\int_0^t\sqrt{b/a}\,dt,\quad L=y(1),\quad
 \rho(y)=(a b)^{1/4},\quad w=\rho v .
\]
Primes on quantities in the next display are derivatives in y. Direct expansion gives
\[
 -w''+[V(y)+s C(y)+\lambda]w=0,\quad
 V=\mu/b+\rho''/\rho,\quad C=c/b,
\]
with back coefficient \(\widetilde H=H/\rho(L)^2-\rho'(L)/\rho(L)\) if finite (same Dirichlet form if ideal). For the unit incident v the front measurement is
\[
 Y=\rho(0)^2\,[-w'(0)/w(0)]+\rho(0)\rho'(0).
\]
Thus fixed V,C on [0,L], canonical backing and front rho,rho' give identical admittance functions. This is the classical Liouville transformation; the point here is what remains physically nonidentifiable even when extra film data are held fixed.

## A physical ambiguity preserving four independent aggregate constraints

Use L=1 and a reference \(\rho_0(y)=1+\tfrac15\sin(2\pi y)\). Fix a **known normal conductivity** \(a_0=(\int_0^1\rho_0^{-2}dy)^{-1}\), positive constant V_0 sufficiently large, and nonconstant \(C(y)=1+\tfrac1{10}\cos(4\pi y)>0\). For any sufficiently small interior perturbation rho of rho_0 meeting the four constraints below, define its physical inverse coordinate and coefficients by
\[
 t(y)=a_0\int_0^y\rho^{-2}dz,\qquad
 a(t)=a_0,\quad b(t(y))=\rho^4/a_0,\quad
 \mu(t(y))= b(t(y))(V_0-\rho''/\rho),\quad
 c(t(y))=b(t(y))C(y).
\]
The positivity follows by choosing V_0 larger than the uniform upper bound of rho''/rho in the small family. The four optical integrals to hold fixed at their reference values are
\[
 \int\rho^{-2},\qquad \int\rho^2,\qquad
 \int|\rho'|^2,\qquad \int C\rho^2 .
\]
They respectively enforce t(1)=1, tangential conductivity total, reaction total (use integration by parts on \(\int\rho^2 V_0-\rho\rho''\), with endpoints fixed), and storage total. Physical H is the same since perturbations are supported in the strict interior and leave both endpoint jets unchanged. Thus every member has the same canonical V_0,C and endpoint factors while satisfying all the physical constraints.

There is a nontrivial smooth local curve obeying all four constraints. Their first derivative functions up to constants are \(\rho_0^{-3},\rho_0,\rho_0'',C\rho_0\). Since \(\rho_0''=-4\pi^2(\rho_0-1)\) and \(\cos(4\pi y)=1-2\sin^2(2\pi y)\), independence reduces to the four functions \(r^{-3},r,r-1,r[1+\tfrac1{10}(1-2((r-1)/(1/5))^2)]\) on the range of rho_0. They are independent: multiply by r³ and inspect the highest polynomial degree, then the remaining degrees. Equivalently the checker exhibits four rational evaluation points with nonzero determinant. Choose four disjoint smooth interior bumps whose normalized evaluations approximate that invertible derivative matrix; add a fifth disjoint nonzero bump. The implicit function theorem varies its amplitude while adjusting the first four to preserve the exact constraints. The resulting rho truly changes, and with a known constant a a fixed physical b(t) would fix y(t) and rho(y), so these are genuinely different physical depth profiles, not just a relabeling of a recorded b. Their entire admittance functions still coincide exactly.

## What additional calibration does suffice in the ideal full-data model?

In contrast, independent knowledge of **both** positive profiles a(t) and c(t), combined with the full continuous static- and positive-Laplace admittances in this model, fixes the remaining coefficients. For each fixed s, large lambda first gives rho(0)^2 and rho(0)rho'(0), because the normalized regular-interval Weyl slope at large positive lambda is sqrt(lambda)+O(lambda^-1/2). This can also be seen by comparing at fixed s with constant upper and lower bounded potentials and the same canonical back. The full resulting Weyl function determines the canonical interval, potential V+s C and back condition by the classical finite-interval inverse theorem. Two distinct s values separate V and C. In physical coordinates the monotone identity
\[
 \int_0^{y(t)} \sqrt{C(z)}\,dz = \int_0^t\sqrt{c(r)/a(r)}\,dr
\]
fixes the coordinate; hence b=c/C(y(t)), rho and then mu are determined. This sufficiency assumes ideal continuous-mode data and independently calibrated profiles, not finite noisy reads in a generic geometry.

For the underlying inverse theorem see [Simon, A new approach to inverse spectral theory](https://annals.math.princeton.edu/1999/150-03/p07), and [Eckhardt–Gesztesy–Nichols–Teschl on Sturm–Liouville inverse theory](https://arxiv.org/abs/1210.7628). The result here is the constrained physical family and which additional calibration removes it; it does not claim to invent the Liouville gauge or recover actual film profiles from experiments.

    sha256sum -c SHA256SUMS
    python3 check.py | cmp - replay.txt
