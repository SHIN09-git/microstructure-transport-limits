# Two elastic leakage sweeps unfold a folded orientation readout

Author-checked inverse result for the [critical short-rod elastic interface](https://github.com/SHIN09-git/microstructure-transport-limits/blob/0141b191c7babcaa215d439d6fe72696d149d560/short-bridge-critical-elasticity/README.md), not an instrument or measured material. Orientation-dependent stiffness with imperfect interfaces has prior literature, e.g. [Schjødt-Thomsen and Pyrz](https://www.sciencedirect.com/science/article/pii/S0266353801000094). Here the new issue is exact information loss from a cubic fold in one controlled sweep, and a finite reconstruction using two distinct folds. The geometry is assumed unchanged across controlled passive matrices.

## What each sweep observes

Keep the stiff rod tensor and geometry fixed, and allow the passive isotropic elasticity to be η_h times a known tensor with shear modulus μ_j and constrained normal modulus L_j=λ_j+2μ_j. Take η_h/g→τ>0 and infer the limiting contact spring K_j(τ). The derivation of the critical matrix series law permits this distinct passive tensor: it only replaces the matrix energy by τU'ᵀM_jU' with M_j=diag(μ_j,μ_j,L_j); the rod still uses its own E_Y and all other estimates are unchanged. With fixed known slabs the contact compliance can be de-embedded from constant exterior vector loads by subtracting their known matrix compliances.

Write X=t·n=1/s∈(0,1], C=β0 E_Y, and define the finite symmetric-matrix measure ν on X by

    ν(E)= ∫_{X(z) ∈ E} C X(z) t(z)t(z)ᵀ dz.

This encodes tangent second moment conditioned on speed (its trace fixes the weighted mass) but not the full angular measure or height order. Sherman–Morrison transforms the observed sweep into

    M_j [M_j^-1 − τ K_j(τ)^-1] M_j
       = ∫ [τ + r_j(X)]^-1 dν(X),
    r_j(X)=(C/μ_j)(X − γ_j X³),      γ_j=1−μ_j/L_j.

The known scaling C/μ_j is immaterial to folding. Exact values on a positive open τ interval determine the matrix pushforward under f_γ(X)=X−γX³: analytic continuation to large τ yields all moments, and finite measures have compact support. This assertion concerns exact data, not stable analytic continuation from instrument values.

## Finite unfolding at the pushforward-measure level

If γ≤1/3, the map is one-to-one on (0,1], so a single such passive choice is enough. Consider two distinct values γ_1<γ_2, both above 1/3 as necessary for a fold. Equality f_γ(x)=f_γ(y) for distinct positive x,y is exactly

    x²+xy+y²=1/γ,   y=g_γ(x)=(-x+sqrt(4/γ−3x²))/2.

Retain the partner only when it belongs to (0,1] and differs from x. The turning point with a single preimage, or endpoints without a second valid branch, has no partner. These branch ranges and all inverse selections are Borel, as follows directly by monotonicity on each side of the turning point. Let R_i map a measure to its pushforward by the partner, **restricted** to the points with a valid partner. Its measure norm is at most one. The full measure μ+R_iμ is recovered from f_i#μ by distributing each fiber mass to both preimages when there are two, or to the unique preimage when there is one. In particular this lift S_i has norm at most two, for signed or matrix-valued finite measures in total variation. The singleton is not counted twice.

Set H=R_2R_1. A surviving composition sends x to g_2(y), y=g_1(x), whereas g_1(y)=x. The explicit formula gives

    x−g_2(y) ≥ δ := 1/√γ_1 − 1/√γ_2 > 0,

by rationalizing the difference of square roots and bounding their denominator by 2/√γ_1+2/√γ_2. When either partner is missing the mass is discarded by H. Since the coordinate lies in (0,1], H^N=0 for any integer N>1/δ. The identity

    (I−H)μ = S_2(f_2#μ) − R_2 S_1(f_1#μ)

therefore gives an explicit inverse by applying I+H+…+H^(N−1). For arbitrary finite signed differences, and componentwise or in matrix total variation, it proves

    ||μ||_TV ≤ 2N ( ||f_1#μ||_TV + ||f_2#μ||_TV ).

This quantitative statement starts from the two **pushed measures**. It does not condition their estimation from a finite or noisy collection of measured springs, for which the preceding Stieltjes step is a distinct problem. It shows exactly how two folded passive settings can determine the joint speed–quadratic-orientation measure.

## One ordinary sweep can fail even with all electrical sweeps

At γ_1=25/37, x_1=3/5 and x_2=4/5 fold together to 84/185. Build smooth curves from signed horizontal pulse pairs as in the [full electrical leakage ambiguity](https://github.com/SHIN09-git/microstructure-transport-limits/blob/838ddd7371264dee6c42e920a3591377ad44bc1b/short-bridge-full-leakage-family/README.md): opposite signs of the same profile cancel lateral shift and all odd cross terms. For each chosen speed use identical fixed smooth rising/falling ramps and vary only the plateau lengths. Use four signed pulse pairs per level, two with plateau width w_i+δ_i and two w_i−δ_i, widths positive. In one specimen allocate one of each length along each of x and y. In the other allocate both plus-width pairs along x and minus-width pairs along y (either δ_i may be negative). The ramp distribution across orientations remains identical, the combined speed histogram remains identical, and straight end collars are unchanged. All curves are smooth and axially monotone with small-radius tubes at the original scales.

The change of ν at plateau speed x_i is a common constant times δ_i x_i(1−x_i²) times diag(1,-1,0). The values of x_i(1−x_i²) are 48/125 and 36/125; choose nonzero widths with δ_1:δ_2=3:(-4), small enough that all plateaus remain positive. The changes then cancel exactly at the shared f_γ1 level, but not in the joint measure. Thus **every** K_1(τ) agrees, as does the entire limiting scalar electrical leakage family since speed histograms agree. For γ_2=3/4 these two plateau speeds map to 219/500 and 52/125 respectively, and their difference is seen by the second mechanical sweep. This is an ambiguity of ideal limiting operators, not finite-size equalities or a measurement recipe. Nor does it show nonuniqueness when the first passive choice is already injective.

Replay verifies the exact fold and width cancellation arithmetic: python3 check.py | cmp - replay.txt.
