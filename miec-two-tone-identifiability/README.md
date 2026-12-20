# Two low-frequency tones suffice for the proportional-contact MIEC inverse

Analytic note, author self-check. Keep the model and known DC invariants of the [local derivative classification](../miec-proportional-low-derivative-classification/README.md), known proportional contact splits and I≠E. Fix H and an independent nondegenerate compact prior interval 0<p_min≤p=ρ/x≤p_max with p_min<p_max, where x=[(θ−1/2)²+1/12]^−1∈[3,12]. DC impedance is known for this analysis. The unknown physical ρ=C/k and θ are only inferred within this restricted model, not through a general unknown series calibration or arbitrary interfaces. The actual sample need not be measured or synthesized to use this theorem as a design obstruction.

For every sufficiently small known ω>0, the **two complex impedance values at ω and 2ω** identify (p,x), modulo the exact x=3 versus x=12 alias at the same p. Data from only **one** such nonzero tone at this thickness have distinct exact solutions in the interior. With deterministic absolute complex measurement error ε and exact DC baseline, the worst-case resolution in the parameter metric is of order min(1,ε/ω³), up to prior-dependent constants, comparing upper bounds and adversarial lower bounds for measurements in |ν|≤2ω. For the lower bound at additional (even adaptive) tones at the same H, the same absolute error applies independently as a bound at each requested tone, not a probabilistic noise assumption.

## Reconstruction and finite-tone identifiability

Write F(s)=Z(s)−Z(0)=−M1 s+M2 s²−M3 s³+O(s⁴), and c_j=d² H^(2j+1)/(H+Λ)², so A_j=M_j/c_j. With real coefficients and fixed r=Λ/H, construct
```
f_1=Im F(iω)/ω,                 f_2=Im F(2iω)/(2ω)
hat M1=(f_2−4 f_1)/3,           hat M2=−Re F(iω)/ω²,
hat M3=(f_2−f_1)/(3ω²).
```
The observed three-feature map uses hat A1, hat A2/hat A1², hat A3/hat A1³. In exact data it is C^1 uniformly O(ω²)-close to
```
T0(p,x)=(p, V2(x), V3(x)),
V2=(5r+1)(x/12−x²/180)−r²/(1+r),
V3=x³ J3(x).
```
Here J3 is the exact Robin Green moment from the companion note. The uniform Taylor bound including derivatives follows from analytic finite-interval transfer matrices in s, p and θ near the compact physical prior; the DC denominator has uniformly no zeros there. The scalar impedance is invariant under θ↔1−θ, so its analytic dependence near θ=1/2 is analytic in (θ−1/2)², including at x=12. At the opposite endpoint θ=0 or 1, transfer equations use finite resistive contact lengths including zero without any division by them. Because the true spectra at x=3 and x=12 are equal at a given p, both T0 and the finite-tone feature map identify those endpoints exactly. For perturbed data, when ε is large enough to invalidate dividing by hat A1 one may return an arbitrary point in the fixed prior; the claimed cutoff bound is then trivial.

For clarity why uniform local estimates give actual exact finite-tone injection, use the parameter distance
```
distance((p,x),(p',x'))=|p−p'|+min(|x−x'|,9−|x−x'|).
```
The limiting feature map is bi-Lipschitz in this metric. Indeed V2 identifies x up to x'=15−x, and the exact identity
```
V3(x)−V3(15−x)
=(12−x)(x−3)(2x−15)(14r²+7r+1)/1512
```
separates every distinct pair except the endpoints. The curve tangent does not vanish: V2' only vanishes at x=15/2, where differentiating the last identity gives V3'≠0. At the glued endpoint, the two inward tangent vectors have the same positive V2 component but different V3 components, since the linear inward expansion of the displayed difference near x=3 is nonzero. They are linearly independent, so chords between nearby opposite ends are bounded below by a constant times the sum of the inward distances. This follows by comparing v_L A−v_R B to its two independent columns, for A,B≥0, and absorbing o(A+B). Ordinary same-side Taylor expansion handles the remaining near pairs, and compactness plus injectivity handles all separated pairs. The p coordinate is independent. Thus T0 has a strict uniform lower Lipschitz bound.

The C^1 difference of the finite-tone map from T0 has O(ω²) Lipschitz constant also across the glued joint, because its values coincide at the two endpoints and one may integrate its derivative along the shorter path. With sufficiently small ω the lower Lipschitz constant remains positive, which proves exact identification from two tones. Additive complex data error ε propagates through the feature map by at most C ε/ω³ in the informative small-error regime. Choose a parameter point minimizing distance to the noisy feature vector (compactness suffices); the exact lower Lipschitz bound then gives error at most C ε/ω³. This is a deterministic stability theorem on the announced prior, not about device subtraction or numerical roundoff.

## One-tone exact nonidentifiability and arbitrary low-band obstruction

At one tone the equivalent two real features are −Im F(iω)/ω and −Re F(iω)/ω², whose smooth continuation at ω=0 is (M1,M2). Choose p in the prior interior and x in (3,12) unequal to 15/2. At ω=0 the paired interior x'=15−x has the identical two features. The Jacobian of (M1,M2) with respect to (p,x) there is nonsingular: p>0 and V2'(x')≠0. The implicit-function theorem therefore gives, for every sufficiently small ω, a distinct nearby solution at x' to the exact two-real one-tone data of the first model. This construction remains interior and is not the ideal/symmetric exact-all-frequency ambiguity. It does not prove single-tone failure if data at multiple thicknesses are added.

For the quantitative lower bound use same p and x=15/2+δ, x'=15/2−δ with small δ. These have identical DC, M1 and M2. Their whole low-band responses differ by at most C δ ω³ (uniform derivative bound on the analytic Taylor remainder after order two). Choosing δ a sufficiently small multiple of min(1,ε/ω³) makes the midpoint data at each frequency feasible for either specimen. Any decision based on that common data, even adaptively selected tones, has error at least δ in the parameter metric for one of the two specimens. The ω³ threshold is therefore an information limitation of the stipulated low-frequency two-terminal electrical observation, not merely a cost of the proposed estimator.

## Replay

`python3 check.py | cmp - replay.txt` checks the limiting midpoint and endpoint tangent separation and the finite-tone feature identities with synthetic Taylor coefficients. Exact full transfer analyticity, one-tone implicit reconstruction and small-ω injection follow from the proof, not the synthetic table.
