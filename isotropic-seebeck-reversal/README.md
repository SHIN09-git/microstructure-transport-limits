# Isotropic longitudinal Seebeck sign reversal in 2D and 3D, with the optimal exponential scale

Research note, author checked, not peer reviewed. This strengthens the [finite-coupling sign and optimality theorem](../finite-coupling-seebeck-exponential/README.md): the effective electrical, open-circuit thermal, and Seebeck tensors can all be **isotropic**, exactly in finite-period examples. No sample manufacture, device efficiency, thermal-interface behavior or priority claim. The local coefficients are nondimensional.

Use isotropic phases with electrical conductivity identically one, 1≤k≤1+h and 0<S≤τ. For d=2 or d=3, for sufficiently small h>0 and for every 0<τ≤τ_0 there are three-phase periodic composites with exact dihedral-square symmetry (d=2) or full cubic symmetry (d=3) and effective Seebeck tensor σ_S I satisfying
```
σ_S ≤ −c τ exp(−C/h).
```
Positive constants are independent of h and τ on these ranges. The same exp(−c/h) upper bound on reversal magnitude as in the previous note applies: in d=3 the periodic projection estimate is unchanged except for dimensional constants (each component remains a second-order Riesz transform). Thus the two-sided exponential scale remains optimal under this symmetry. The finite hierarchy grows with 1/h and its phase fractions can be extremely small.

## 1. Rotate the whole thermal gradient, not just one loading

Use the nested dilute two-thermal-value laminates from the [weak-coupling companion](../weak-contrast-seebeck-sharp-exponential/README.md), with R=1+h and alternating hosts 1,R. Each ideal force transfer in the plane is
```
T_r(n) = I+(r−1) n n^T,    r∈{R,R^(-1)}.
```
Take its determinant-one part r^(−1/2) T_r(n). If r=R^(-1), replacing n by its perpendicular makes this determinant-one part identical to the one for r=R and normal n. As ratios alternate, scalar prefactors cancel over any even block. Let B be any fixed positive symmetric 2×2 matrix of determinant one with eigenvalues exp(a),exp(−a), a≥0. Repeat a block of an even number of these maps using its principal direction or the perpendicular as dictated by the ratio so that the block has eigenvalues R^(m/2),R^(−m/2). Round 2a/log R to an even integer m (or take an empty block if a=0). This block approximates B in operator norm by O(h), using only O(1/h) levels. The fact that the ratios are prescribed and alternate is therefore no obstruction.

Here is an explicit finite product of such positive symmetric matrices equal to the planar map −I. Take
```
A=diag(e^a,e^(-a)),   B=[[cosh a,sinh a],[sinh a,cosh a]],
C=((AB)^T(AB))^(-1/2),   tanh^2 a = 1/sqrt(3).
```
All three have determinant one and are positive symmetric. The orthogonal polar factor ABC is a rotation whose angle has tangent ((AB)21−(AB)12)/((AB)11+(AB)22)=−tanh² a and whose cosine is positive. Thus it is rotation by −π/6 and (ABC)^6=−I. Use the 18 approximate blocks in the chosen product order (read the outermost transfer first, i.e. rightmost). The finite number of block rounding errors gives O(h) total error. The number of levels N is bounded by C/h.

The weak-coupling companion's exact single-level bounds apply to every vector: the real thermal force-transfer map differs from its ideal one by at most 12wh in operator norm, and its norm is ≤1+2h for 12w≤1. A telescopic product estimate gives O(w h N exp(2hN))=O(w) error. Take fixed w small and then h small, so the target-layer matrix M in 2D satisfies ∥M+I∥≤0.05. For each fixed h the finitely many normals can also be approximated by rational unit normals while preserving this strict margin, by starting with a smaller error budget. The innermost target fraction m=w^N is at least exp(−C/h). In 3D use the same motif independent of the third coordinate; then M_3=diag(M,1) and ∥M_3−diag(−1,−1,1)∥≤0.05. In either dimension all other microscopic material points carry the two isotropic thermal host values and zero local S before the final shift.

## 2. An exactly symmetric texture preserves a negative average in the targets

Work on a centered unit square or cube. Partition it into the equal-volume fundamental chambers of its full signed-permutation group: in 2D one chamber is 0<y<x<1/2; in 3D one is 0<z<y<x<1/2. Fill one chamber by the above motif at fine scales, and extend by each chamber's signed-permutation image; chamber boundaries have measure zero. This coefficient field is exactly invariant under the finite orthogonal group, even before homogenization. Every effective spatial block of the two-channel tensor then commutes with the entire group by rotating correctors. Coordinate reflections force diagonal blocks, and permutations equalize their diagonals; this applies to the electric/thermal mixed block even without assuming it symmetric. All three measured tensors claimed above are therefore scalar spatial multiples of I. In particular, there is no transverse forcing ambiguity.

For the lower bound, first pass to scale-separated motif cells within each chamber. Let K_Q and M_Q=Q M_d Q^T be the thermal tensor and the target-force map in an oriented motif, and let g=e_x+∇u be the chamber-scale scalar thermal field. Every K_Q lies between I and (1+h)I. Testing its stationarity with u gives ∥g−e_x∥_2≤h and ∥g∥_2≤sqrt(1+h). The bounded local force matrix M_Q acts on this coarse field, and each chamber has the same local target fraction m; thus the mixed first derivative per target volume is the x component of
```
∑_Q ∫_(chamber Q) M_Q g .
```
This identity follows by differentiating each hierarchical energy with respect to a target-only Seebeck coefficient: at zero coupling electric correctors vanish on all scales, and the thermal cell-force maps are precisely the single-layer transfers and the coarse field. It also follows from the first-variation formula in the weak-coupling companion. The corresponding target thermal L² energy per volume is ∑_Q∫_(chamber Q)|M_Q g|², by independently varying the target thermal coefficient.

The signed-permutation average of M_d equals (tr M_d/d)I; its x entry is at most −0.95 in 2D and at most −0.30 in 3D. The difference caused by g−e_x has norm ≤1.05 h by Cauchy–Schwarz. Also the target L² energy per volume is at most (1.05)²(1+h). For small h this gives a conditional mean x gradient less than −0.2 in both dimensions and an RMS bounded by 2.

To pass these strict first-variation estimates to actual periodic coefficients, take the reiterated fine scales in each chamber in the usual order; the fixed chamber boundaries have zero measure. For target measure the limits are the local volume fractions. For the target mean and the local gradient energy use, as in the finite-coupling companion, the uniform O(b²) variational remainders for the two independent target-only perturbations (Seebeck and thermal). Convergence of effective matrices at fixed b, then b→0, implies convergence of the derivatives. Choose a sufficiently fine actual group-invariant coefficient for each h, with target set T of measure comparable to m, satisfying ∫_T g_(0,x)≤−0.2|T| and ∥1_T g_0∥_2≤2sqrt(|T|) (use the stronger preceding limits to leave room). The group invariance is exact for each such coefficient, independent of convergence.

## 3. Uniform finite-coupling sign

With the local unshifted S=(τ/2)1_T, exact open-circuit electric projection from the finite-coupling companion gives
```
∫_T (g_(τ/2))_x ≤ (−0.2+2(τ/2)^2)|T|.
```
For τ≤0.1 this is strictly negative with size bounded below by a fixed fraction of |T|. Add a common local S offset τ|T|/40, which shifts the effective tensor by exactly that scalar times I. The phase values then all lie in (0,τ], because |T|≤1, and the effective sign and magnitude −c τ|T| remain. The bounds carry over to any unit direction by exact isotropy. This argument works at fixed small τ as h shrinks (not merely the derivative at τ=0).

## Replay and boundaries

Run `python3 check.py | cmp - replay.txt`. It numerically checks the explicit SPD factorization of −I, the full group averages, and the rounded block construction at several contrasts. These are float regressions; the sign and limiting transport claims follow from the proofs above. For earlier apparatus and constitutive boundaries see [Bergman–Levy, thermoelectric composite media](https://doi.org/10.1063/1.349830) and [Grabovsky, exact relations in 2D thermoelectricity](https://arxiv.org/abs/2010.05051). No assertion is made of a reversal in two-phase isotropic composites; the [two-phase obstruction in aligned axes](../same-sign-longitudinal-seebeck/README.md) applies particularly to an isotropic effective tensor.
