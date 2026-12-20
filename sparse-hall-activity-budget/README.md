# Hall reversal with a separate budget on active material

Research note, author checked, not peer reviewed. This adds an independent constraint on material with a nonzero Hall contribution to the [dilute Ohmic contrast theorem](../dilute-hall-reversal-volume/README.md). The two volume budgets are not assumed equal, and this is not evidence for a manufacturable array of rare active sites.

Use the same 3D skew-linear model, 1≤σ≤1+h, 0≤a≤1, and a sufficiently small fixed normalized field amplitude 0<t≤t_0. The Ohmic contrast support has volume at most V≤1 and the support of a has volume at most f≤V (zeros are allowed and necessary for this separate support budget). Let W(h,V,f) be the greatest negative axial Hall conductivity coefficient divided by t as defined in the companion. For universal c,C>0 and sufficiently small h>0,
```
c min{ V exp(−C/h), f (V/f)^(c h) }
   ≤ W(h,V,f) ≤
C min{ V exp(−c/h), f (V/f)^(C h) }.
```
In the very sparse regime the attainable response per active volume can grow as a positive power proportional to h, even though the net signal goes to zero with f. The bounding constants in the two exponents need not agree. A cubic example attains the lower order; at zero field its Hall tensor is scalar, and along a cubic axis the finite-field resistive sign also reverses in this constitutive model.

## Upper bound from the two different volume controls

The dilute theorem already bounds W by C V exp(−c/h). For the other bound, the zero-field corrector G_0=I+D obeys ∥D∥_p≤C V^(1/p) with p=c_0/h≥4 from the same localized Helmholtz estimate. On the active support T of measure at most f it follows by Hölder that
```
∫_T |G_0|² ≤ C f + C V^(2/p) f^(1−2/p) ≤ C f (V/f)^(2/p).
```
The field correction satisfies ∥G_t−G_0∥_2≤t ∥1_T G_0∥_2 by the coercive skew-cell calculation in the companion. Consequently ∫_T |G_t|² satisfies the same bound up to a uniform constant, and the cofactor expression bounds the axial Hall coefficient in absolute value by C times that integral. This proves the claimed upper envelope regardless of texture or how a is distributed inside T.

## Lower bound: amplify the inverted cofactor without losing its sign

Let R=1+h. Take the bounded target-force matrix from the [thermal cubic rotation construction](https://github.com/SHIN09-git/microstructure-transport-limits/blob/6da5499659795416bf0371ce1ed8348cd0272900/isotropic-seebeck-reversal/README.md), with the planar rotation now in the xz plane. Its target M_0 is as close to diag(−1,1,−1) as a fixed tolerance requires; its retained volume is w_s^N with N≤C/h and w_s a fixed small fraction. The steering maps tolerate any innermost tensor within O(w_s h) of the final prescribed host, because the force comparison errors along N levels then sum to O(w_s). If needed add a fixed dilute buffer with host 1 between the steering and the amplifier below, multiply its near-identity diagonal force map into the statement, and account for its fixed retained factor. Equivalently choose the amplifier fraction w below w_s. This preserves the steering estimate.

**Diagonal amplifier.** Put an inner hierarchy of m cycles of four scalar laminations below that steering, each retaining a fixed fraction w≪1 of the previous tensor. From the pure innermost phase outwards one cycle uses host R normal x, host 1 normal z, host R normal y, host 1 normal z. The innermost phase can be σ=1. All pure electrical effective tensors in the amplifier are diagonal. Every high-R step amplifies its xy normal component by 1+c h to 1+C h (the previous retained diagonal tensor is close to its low host 1); the low-host steps contract z and leave x,y untouched. For the macroscopically prescribed forces the resulting target map is D_m=diag(X_m,Y_m,Z_m), with X_m,Y_m≥exp(c h m) and Z_m≤1. These statements follow from the scalar normal factor 1/[w+(1−w)k_previous/κ_host]. A low-host effective tensor differs from I by at most C w h, so the high-host amplification is uniformly nontrivial; conversely a high-host effective tensor is within C w h of R I. The first high step acts on the innermost σ=1.

In addition X_m/Y_m=exp(O(h)) **uniformly in m**. To see this, each update on a diagonal tensor is a contraction in the sup norm, with derivative at most 4w (arithmetic update has derivative w and harmonic update derivative ≤wR²). Let F be the first two updates and P the interchange of x,y; the full-cycle map is (P F)^2. Its unique stationary orbit has the two high-host amplifications equal, by the swap. The error to that orbit decays geometrically from initial size O(h), and the log of each gain is uniformly Lipschitz in the prior tensor. Summing this discrepancy proves the uniform ratio. Hence |D_m M_0|²≤C X_m Y_m. Also
```
tr cof(D_m M_0)
 = −Y_m Z_m + X_m Z_m − X_m Y_m
       + O(tol)(Y_m Z_m+X_m Z_m+X_m Y_m)
 ≤ −c X_m Y_m ,
```
since X_m,Y_m≥1, Z_m≤1 and their ratio is 1+O(h); choose the steering tolerance sufficiently small beforehand. The same algebra gives ∥cof(D_m M_0)∥≤C X_m Y_m. This balance is important: amplification of only one electric component would not control the correction at a fixed small t through local energy.

**Cubic texture and dilute placement.** Take the signed-permutation chamber texture of this composite and place it in a centered cube of volume V, background σ=1 outside; fill the cube with fine repeats preserving the cubic symmetry. At successive cell limits the scalar Ohmic tensors remain between I and (1+h)I. The zero-field coarse corrector on the pocket differs from identity by O(h) in L² relative to pocket volume, as in the dilute theorem. Its fine-level force inside a chamber is the motif's local matrix times this coarse gradient; on the chamber (within the interior motif) the same energy estimate gives O(h) additional L² normalized difference. Equivalently these are two applications of the dilute lemma, first at full volume inside the motif texture, next on the pocket. The amplification cofactor has norm ≤C X_mY_m, so replacing the coarse cofactors by identities costs at most C h times this same magnitude on each averaged level. The group average of the target cofactors has scalar trace at most −c X_mY_m. Therefore the negative weak axial response is at least c f_m X_mY_m, while the target energy is at most C f_m X_mY_m. Here f_m is total target fraction: a fixed steering/buffer fraction times V w^(4m). For each fixed m,V,h pass these integrals to finite cubic approximants by target perturbation and homogenization as in the companions. The weighted cofactor correction at field t then costs O((t+t²) f_m X_mY_m), so the negative bound persists for small absolute t_0.

**Choosing the number of cycles.** The starting target fraction f_0 is V w_s^N up to a fixed buffer factor, so f_0≥c V exp(−C/h). Let m be the least integer with f_m≤f/2, leaving room for finite-period volume approximation. Thus f_m is bounded above and below by fixed factors times min{f,f_0}. The amplifier estimate gives X_mY_m≥exp(c h m)=(f_0/f_m)^(c' h) after adjusting the constant. Hence f_m X_mY_m≥ c min{ V exp(−C/h), f(V/f)^(c' h)} (use f_0^(c'h)≥c V^(c'h)). Assign a=1 only to the target; all other phases carry a=0. The number of complete phase types is three, including the two equal-Ohmic-value phases distinguished by their Hall activity. If all a must be strictly positive, the same construction allows a uniform positive shift smaller than the negative margin, but then the support of a is no longer f; in that reading f is only a budget on the excess above the common baseline. No such shift is used for the stated absolute-support result.

## Replay

Run `python3 check.py | cmp - replay.txt`. The checker evaluates amplification and cofactor balance of a finite orthogonal hierarchy for sampled weak contrasts; it is a regression, not a certified finite cell or a measurement. The earlier primary citations and weak-skew constitutive qualifications remain as in the main Hall note.
