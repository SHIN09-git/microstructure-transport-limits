# An anisotropic elastic boundary matrix controls the exact fold crossover

Research note, author checked, not peer reviewed. We generalize the [exact sharp fold](../sharp-fold-exact-membrane-coefficient/README.md) and [joint rounded limit](../rounded-fold-exact-joint-limit/README.md) from bulk density |e|² to any fixed uniformly positive **two-dimensional** linear elastic quadratic form Q on symmetric strains in the x,z section. Interpret this as the extruded, y-invariant two-component membrane problem, or a three-dimensional material for which the suppressed anti-plane component is uncoupled and can be removed by averaging. General coupled three-component elasticity is not asserted. Interfaces, strain E=e_x⊗e_x and membrane law otherwise remain the same. This is theory for an ideal small-strain membrane without bending or residual stress, not a quantitative claim for a manufactured coating.

Define a real positive-definite 2×2 matrix M_Q from the high horizontal-frequency elastic Dirichlet energy of the full space cut at a flat plane: a boundary displacement `Re(A exp(ikx))`, A∈C², costs
```
|k| A* M_Q A
```
for the minimum sum of the upper and lower decaying half-space energies, with horizontal averaging over a wavelength. Put (c_Q=sqrt{det M_Q}), and denote its vertical entry by (m_{22}). Suppose (lambdaepsilon	oetain(0,infty)) and the rounded relative depth obeys ( epsilonlog(1/r)	o Lin(0,infty)). Then
```
ε W → 2β / [1+(2β/c_Q) tanh(2 L c_Q/(π m_22))].
```
The sharp-fold case corresponds to L=∞ with tanh one. For β=∞ take the limit in this expression, (c_Q/	anh(2L c_Q/(pi m_{22}))) (and c_Q at the sharp fold). Thus the sharp leading cost depends on the geometric mean of the two coupled boundary stiffnesses, while the rounded transition also depends on their vertical stiffness.

## 1. Why the summed boundary response is a real SPD matrix

Existence and coercivity for the half-space minimum follow by restricting to one horizontal Fourier wave and using positive linear elasticity; one may use the same trace and weak half-line arguments as in the isotropic |e|² note (uniform equivalence to |e|²). The scaling with |k| follows by rescaling the normal coordinate. Each half cost is Hermitian in the complex amplitude; central inversion (x,z)↦(−x,−z) changes the sign of the symmetric gradient but not Q and takes the upper half with amplitude A to the lower with conjugate amplitude. Therefore the summed matrix is real symmetric, and is positive definite by comparison with the already computed |e|² half-space trace cost. A reflection of z alone is neither claimed nor needed for anisotropy.

For a strip with two boundaries the high-frequency energy approaches the sum of its individual half-space costs uniformly on unit trace vectors: upper by localized half-space fields, lower by rescaled disjoint collars, local weak compactness and the finite-energy half-line argument. This proof only needs uniform equivalence to |e|², not isotropic Euler modes. On the two lines in the period cell, each sheet receives one lower and one upper cost. Thus for sufficiently high horizontal modes, their energies are arbitrarily close in relative terms to the minimum energy for the scalar-vector comparison form
```
∫ Σ_(α=x,z) (∂_α w)^T M_Q (∂_α w).
```
Its own per-sheet high-mode energy is exactly the corresponding leading full-half-space cost (the fixed-width strip interaction vanishes in the rescaled limit). The graph shear changes the true elastic bulk energy by O(ε) relatively by positive definiteness and Korn. Finite low modes are treated as in the previous exact-fold estimates; they do not contribute the local leading corner jump. Thus it suffices to compute the local corner energy for this comparison form with the physical traces.

## 2. Local anisotropic corner

Use t=ε log(r_0/radius) in each small disk, let V(t) be the signed limit of ε times the angular mean of the vertical displacement. The same local trace argument gives V(0)=0; for rounded L finite it gives V(L)=Δ/2 from the rounded-core jump Δ, while sharp L=∞ only asks finite energy. We explain what changes with M. After taking the scaled radial averages, the vertical derivative V' contributes (2pi m_{22}(V')^2). There is no extra horizontal radial degree of freedom at this order: ε times the mean horizontal displacement tends to zero locally in t. Indeed the face identity `q=x+u+ε s v` bounds that scaled horizontal value on the rays by o(1): q has bounded face derivative and absolute trace mean O(ε^(-1/2)) from the global bulk bound (or one may subtract an ambient constant); ε times the finite low-mode correction is also o(1). The angular gradient bounds make the mean and ray values differ by o(1) after multiplication by ε. Its t derivative is bounded by radial coercivity and hence converges weakly to zero on compact intervals. Weak lower semicontinuity gives exactly the displayed vertical radial coefficient, even when M has an off-diagonal entry.

Across the two rays the leading horizontal displacement jump is (D=Delta-2V) as before. The vertical **unscaled angular** jump W is free. The two semicircular angular energies bound below
```
(2/π) min_W (m_11 D²+2m_12 D W+m_22 W²)
 = (2/π)(det M_Q/m_22) D².
```
This follows from Jensen separately on each half circle and completing the square. The cross term must be minimized rather than silently discarded. The lower is attained in the limit by linear angular interpolation with vertical jump (W=−m_{12}D/m_{22}), centered about the chosen radial vertical value. Its centered ray additions do not change the leading horizontal constraint (only their sum couples through the opposite slopes). Their radial energy is lower order in the logarithmic scale. Near a rounded plateau D=0, so the added angular correction vanishes there. These choices fit the same admissible trace and bulk-extension construction as the previous exact limits.

With (Y=Delta-2V), the resulting scalar functional is
```
∫_0^L [(π m_22/2)(Y')² + (2 det M_Q/(π m_22)) Y²] dt.
```
Its endpoint values are Y(0)=Δ and Y(L)=0 (or a finite-energy decay at infinity). The minimum is
```
c_Q coth[2 L c_Q/(π m_22)] · Δ²,
```
by the elementary hyperbolic solution, with coth one in the sharp case. Summing two folds on each sheet gives least corner cost half this coefficient times the square of the total jump. The remaining scaled membrane energy per sheet is β times the square of one minus that total jump. Optimizing and then summing two sheets gives the formula above. Low-mode bulk terms of the upper trials are negligible as in the sharp/rounded notes; vertical angular additions are bounded, and do not change their uniform L¹ trace estimates.

## 3. Explicit examples

For isotropic (Q(e)=2mu|e|^2+Lambda(operatorname{tr}e)^2), use κ=|k| and the real Fourier block (X sin kx,Z cos kx). The positive half-space decaying mode has (X=(C+B κz)e^{-κz}), (Z=(A+B κz)e^{-κz}), with (B=(Lambda+mu)(A-C)/(Lambda+3mu)); substitution in the Euler equations and pairing endpoint tractions shows the sum of the two half energies has
```
M_Q = [2μ(Λ+2μ)/(Λ+3μ)] I .
```
The denominator is positive under the stipulated two-dimensional elastic positivity. In particular |e|² corresponds to μ=1/2, Λ=0 and M=(2/3)I.

For the anisotropic example (Q(e)=|D e D|^2) with (D=operatorname{diag}(d_x,d_z)>0), change coordinates to (x/d_x,z/d_z) and displacement to D times the original. The transformed strain is D e D, transformed wave number is d_x k and normal-volume factor d_z; horizontal cyclic means remain normalized. Thus (M_Q=(2/3)d_xd_z D^2). The rounded logarithmic attenuation factor has argument (2L d_x/(pi d_z)), while (c_Q=(2/3)(d_xd_z)^2). Anisotropic stretching of the bulk therefore affects the rounded and sharp coefficients in different ways, even in this homogeneous model.

## Replay

With Python 3 and SymPy, run `python3 check.py | cmp - replay.txt`. It verifies the Lamé half-mode and work identity, the matrix Schur complement and determinant factors, and the final two-sheet coefficient algebra. The asymptotic trace limit and assumptions are on the stated mathematical model.
