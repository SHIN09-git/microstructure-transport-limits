# Exact membrane transition for sharply folded periodic sheets

Research note, author checked, not peer reviewed. This strengthens the [order-of-magnitude sharp-fold result](../sharp-fold-membrane-transition/README.md) for its same unit periodic two-sheet triangular corrugation, normalized strain E=e_x⊗e_x, and homogeneous bulk density |e|². If ε↓0 and λ ε→β∈(0,∞), then
```
ε W_(ε,λ)(E) → 2β/(1+3β).
```
For λ ε→∞ the same scaled energy tends to 2/3. If λ→∞ but λ ε→0, W/λ→2. These numerical constants use exactly the stated facewise membrane normalization; a different elastic density, surface constitutive law, rounding, or edge bending may change them. No finite-strain or fabrication prediction is included.

## 1. Flattening and high-mode bulk factor

Take y-averaged correctors and set their uncoupled y component to zero as before. Flatten both graph traces simultaneously by the coordinate shift z↦z−ε F(x). For a periodic field the correction to `∫|e(w)|²` under this shear is at most Cε times that energy, by its gradient perturbation O(ε) and periodic Korn; the affine part contributes the fixed |E|² separately since the periodic corrector has zero average strain. Thus the leading ε-scaled bulk energy may be computed on flat trace lines z=0,1/2 in the x,z torus.

We use the following high-frequency comparison for prescribed traces on those two lines. For any ρ>0, for all sufficiently high horizontal Fourier wave numbers the minimum bulk |e|² energy for given traces lies between `(2/3−ρ)` and `(2/3+ρ)` times the minimum scalar-vector Dirichlet energy `∫(|∇u|²+|∇v|²)` for the same traces. To verify the factor, in one real Fourier block write w=(X(z) sin kx,Z(z) cos kx). In a positive half-space z>0, for trace amplitudes (C,A) the decaying minimum has, with ξ=kz,
```
X=(C+B ξ) exp(−ξ),    Z=(A+B ξ) exp(−ξ),    B=(A−C)/3.
```
The Euler equations are those of the [sinusoidal calculation](../sinusoidal-membrane-exact-crossover/README.md); the minimum energy is `k(A²+C²+AC)/3` by its endpoint traction pairing. Reflection changes the sign of AC in the lower half-space. Summing the two gives `2k(A²+C²)/3`; the corresponding scalar-vector Dirichlet energy is `k(A²+C²)` under the same real Fourier normalization. The other real block has the same ratio.

For finite strips as k→∞, rescale z by k. The upper comparison follows by cutting off the decaying half-space trial from each end before they meet, with exponentially small error relative to the rescaled energy. For the lower, any sequence of competitors of bounded normalized energy, with unit end trace vector, has locally weak H¹ subsequences at both rescaled ends: the energy bounds X, Z' and X'−Z, and the end trace bounds Z locally and then X'. Every resulting finite-energy half-line field is globally H¹: after smooth extension across the end, Z belongs to H^(-1) from Z=X'−(X'−Z) and Z'∈L², which together give Z∈L² by Fourier weights. Then X'∈L² also. Weak lower semicontinuity on disjoint fixed collars of the ends, followed by letting their scaled lengths grow, gives the sum of the two genuine half-space minima. The finite-dimensional end traces lie on a compact sphere, so the convergence is uniform in the trace vector. The scalar strip argument is identical or follows directly from scalar Dirichlet modes. Summing strips and blocks gives the claimed comparison. Finite low modes will be controlled separately; the comparison need not hold at them.

## 2. A single fold costs its jump squared in scalar-vector energy

Use the two graph faces with s(x)=F'(x)=±1 and define q=x+u+ε s v on each, where u,v are the flattened trace components. A fold jump Δ is the right one-sided endpoint value of q minus its left value, using lifted x through the periodic end. The membrane on each face is (q'/(1+epsilon^2)) in the axial direction.

First consider lower bounds along a sequence with bounded ε W and with λ ε bounded below. Then q' is uniformly L²-bounded, and changes of q from its one-sided value at distance r from the corner are O(sqrt(r)). Discard any fixed finite collection of low horizontal modes of the trace correction and take the scalar-vector minimum extension of the remaining traces. Its scaled Dirichlet energy is bounded by the high-mode comparison and the overall bound. The discarded horizontal mode **difference across distance r** is O_K(r ε^(-1/2)), and the discarded scaled vertical value ε v is O_K(sqrt ε), by the bulk bound on the fixed modes. Thus neither affects the limiting local estimates below at positive logarithmic distance. The jump Δ continues to mean the physical q jump, not a jump redefined after the projection.

Take a small fixed disjoint disk of outer radius r_0 around each corner of each flat line. In polar coordinates put (t=epsilonlog(r_0/r)) and (V_epsilon(t)=epsilon) times the angular mean of the scalar vertical extension v on that circle (choose the sign of V according to which slopes meet). Uniform scalar scaled energy bounds (2piint |V_epsilon'|^2dt) from below by radial averaging. The angular derivative control of v shows that the two ray values ε v differ from this mean by O(ε) in L² on each finite t interval: use the H¹ circle trace inequality for deviations from the mean and the scaled angular Dirichlet integral. Also (V_epsilon(0)	o0) by an ordinary fixed-annulus trace bound and energy O(1/ε). The endpoint ray difference of u consequently tends in L² on compact intervals (t>0) to (Delta-2V(t)). Here the q variation is O(sqrt(r)), the affine difference is O(r), and discarded low-mode differences vanish by the preceding bounds. For the two semicircles the angular gradient of u costs at least (2/pi) times this ray difference squared. These statements use one-dimensional angular traces on a.e. circle, agreeing with the flat line traces on the two rays. The jumps Δ are bounded along such a sequence by the estimates on any t window away from zero, so pass to subsequences with definite limiting jumps.

Pass first to compact t windows, then exhaust t≥0. The contribution of this corner to the scaled scalar-vector energy is bounded below by
```
inf_(V(0)=0) ∫_0^∞ [2π(V')² + (2/π)(Δ−2V)²] dt = Δ² .
```
The equality follows by setting Y=Δ−2V and completing the square in ((pi/2)(Y')^2+(2/pi)Y^2); a finite-energy competitor has Y→0 along a sequence, and the minimum is attained at (Y(t)=Deltaexp(-2t/pi)). Sum the local scalar lower over disjoint disks and multiply by (2/3−ho) from the high-mode comparison. Let ρ↓0. Thus each physical fold costs at least (2Delta^2/3) at leading scaled bulk order.

The corner cost is attainable in all four disks. Prescribe the desired q slopes and jumps on the two faces, and use the radial scalar vertical profile (V(t)/epsilon) with the minimizing V above and the appropriate sign. Prescribe the exact u ray values from q=x+u+ε s v and interpolate u linearly in angle on each half circle. Its radial derivative contribution vanishes in the scaled energy (it contains O(ε V') in logarithmic coordinates together with the smooth affine term), and its angular cost tends to the stated integrand. Outside the disks the prescribed traces and the outer-circle values have bounded-energy smooth or piecewise Lipschitz extensions independent of ε. For each ε the inner power profile can be cut off at a sufficiently small radius with the correct common limiting trace, retaining the exact q constraints and losing arbitrarily little energy. This gives regular weak trials as in the preceding sharp-fold note.

Now use these constructed scalar traces with the **elastic** minimum bulk extension. Their low Fourier trace amplitudes are uniformly bounded: u is bounded and ( |v(r)|le C log(r_0/r)) along the face from the explicit exponential formula, which has uniformly bounded L¹ norm. Thus for fixed mode cutoff their low-mode elastic cost is O(1). The high-mode comparison bounds their leading elastic cost by (2/3+ho) times the scalar comparison just constructed. Letting ρ↓0 gives the matching fold cost. Changing the bulk extension keeps the prescribed surface strains exactly.

## 3. Sum the jumps and pay the remaining membrane strain

At one sheet let the two limiting jumps be Δ_0,Δ_1 and d=Δ_0+Δ_1. Their sum plus ∫q' over the faces is exactly one by affine periodicity. At finite β, Jensen on the two faces and the convergence of the constant metric factor give scaled membrane cost at least β(1−d)². At β=∞ finite scaled energy forces d=1. The least corner bulk cost for a given d is ((2/3)(Delta_0^2+Delta_1^2)ge d^2/3), with equality at both jumps d/2. Choose constant face slope q'=1−d and those equal jumps in the upper construction. The resulting independent minimum on each sheet is
```
min_d [d²/3 + β(1−d)²] = β/(1+3β),
```
or 1/3 at β=∞. There are two disjoint sheets, giving the stated two-sheet coefficient.

For λ ε→0 with λ→∞, the affine trial bounds W by 2λ(1+o(1))+O(1). Conversely a candidate on this scale has ε W→0, so the local corner estimates (or their finite-window form) force both jumps to tend to zero: the q' and εv errors in the proof are still uniformly bounded or vanish. Thus ∫q'→1 on each sheet, and the same Jensen bound gives W≥2λ(1−o(1)). This last argument uses λ→∞ to remove the O(1) baseline bulk at the stated ratio.

## Replay

With Python 3 and SymPy, run `python3 check.py | cmp - replay.txt`. It verifies the exact half-space Euler solutions and traction work, the scalar corner minimizer's coefficient, and the final membrane-jump quadratic. The bulk and trace limit are mathematical arguments, not a numerical small-radius comparison.
