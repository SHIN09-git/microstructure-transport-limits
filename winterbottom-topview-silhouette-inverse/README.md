# Top-view silhouettes of truncated Wulff bodies recover shape and calibrate the cut

Author-self-checked geometric note, not an imaging or materials experiment. The companion [full-surface Winterbottom note](../winterbottom-normal-cover/README.md) uses normals indexed on each free patch. This different, **weaker observable** is only the complete registered planar outline from above, viewed along the substrate normal. The truncated particle, not the entire free Wulff body, casts each shadow. Each view is registered in consistent physical/crystal coordinates with a common length scale and origin. Independent magnifications, optical perspective, unknown tilt, or contact patch versus silhouette confusion are not assumed away by the result.

## Shape from silhouettes only

Let K be any convex body in R^d, d≥2, with concentric bounds rB⊂K⊂RB. Define S_n=P_n(K∩{n·y≥t}), where n is a unit substrate normal, P_n is the orthogonal projection onto n-perp, and 0≤t<r is the **same intrinsic cut height** at each orientation. No smoothness, symmetry or free-surface normals required. For all directions n, the reconstruction is exactly the subset of RB passing this test:
```
if n·x ≥ t, then P_n x must belong to S_n.
```
In particular the test never extrapolates a silhouette constraint below that substrate plane.

More quantitatively, take a finite δ-net of orientations in Euclidean chordal distance, and measured compact outlines with Hausdorff error ≤ε for their filled planar silhouettes (the measured interiors may be filled before applying the test). Allow a known **upper** threshold T≥t with T<r. Replace the test by: if n·x≥T, require dist(P_n x, measured S_n)≤ε. The retained set hat  K may be closed afterwards. It contains K, and, if δ≤(r−T)/(6R), satisfies
```
d_H(K, hat  K) ≤ 2R/(r−T) * (4R δ + (T−t) + 2ε).
```
This is an explicit deterministic sufficient bound for this model, not a claim that the number of views is optimal.

**Proof.** For x outside K write x=(a+D)z for unit z, with p=az the radial boundary point and D>0. Here r≤a≤R. Pick any unit supporting normal v at p. Then v·z=h_K(v)/a≥r/a. Select a unit n_* with n_*·z=T/a+2δ and with transverse component in a direction having nonnegative scalar product with v. This is possible in d≥2 and T/a+2δ<1 under the stated bound. A sampled n within δ has n·z between T/a+δ and T/a+3δ, so the test applies to x and β=v·n≥−δ. For w=v−βn in n-perp, |w|≤1 and every y in the true cap satisfies
```
w·y ≤ h_K(v) − βt + Rδ.
```
If β≥0 this holds without the last term, by n·y≥t; if β<0 use n·y≤R and |β|≤δ. On the other hand
```
w·x − (h_K(v)−βt)
 = D [v·z−β(n·z)] − β[a(n·z)−t]
 ≥ D (r−T)/(2R) − (T−t) − 3Rδ.
```
The coefficient follows from β≤1 and δ≤(r−T)/(6R); the last bracket lies between 0 and T−t+3Rδ. A retained x cannot beat the true silhouette support by more than 2ε in direction w. Comparing proves the claimed bound also for the closure. At δ=ε=0 choose n exactly, T=t and the same argument rejects every exterior x. All inclusions use closed half-spaces and valid support normals even for faceted K.

## Can the unknown cut be calibrated?

**Not without a reference.** For a sphere of radius r, every silhouette is a disc of radius sqrt(r²−t²). Infinitely many different pairs (r,t) give precisely the same all-view data. This is not solved by having more views.

**A known centered inner radius suffices.** Now let r denote the true centered inradius min_v h_K(v) (not just a certified lower bound). For a silhouette in n-perp its centered inradius is min_{|w|=1,w perp n} h_{S_n}(w). Then
```
m := inf_n (centered inradius of S_n) = sqrt(r²−t²).
```
Every silhouette contains the disc cut from the inner r-ball. For equality choose a touching p=rv with support v, choose n·v=t/r, and use tangent direction w=(v−(t/r)n)/sqrt(1−(t/r)²). The supporting inequality and n·y≥t give h_{S_n}(w)≤sqrt(r²−t²), attained at p. Thus t is calibrated from m and r when t≥0, with no shape ansatz. If t≤τ r for fixed τ<1 and a δ-net has δ≤(1−τ)/6, even the sampled minimum m_δ differs from m by only O_τ(r δ²): aim at v·n_*=t/r+2δ, then a sampled β=v·n differs from t/r by between δ and 3δ. The support bound for the corresponding normalized w is f(β)=(r−βt)/sqrt(1−β²), f'(t/r)=0, and f''=O_τ(r) on the guaranteed compact subinterval of [0,1). Hausdorff silhouette noise adds at most ε to this scalar error. Clipping the estimated minimum to [0,r], the reconstructed t obeys |Δ(t²)|≤2r[O_τ(rδ²)+ε]; at t bounded away from 0 this is linear in the squared-height error, and at 0 the square root is genuinely needed. Indeed two spheres of the same known radius r, cut at t=0 and t>0, have silhouette separation r−sqrt(r²−t²) of order t²/r. A certified upper threshold from this bound may be used in the preceding robust shape test.

**A known unsupported volume also suffices for exact data.** The inverse set for a trial t is increasing with t. If two bodies K,K' actually produce the same registered shadows at cuts t<t' below their respective inradii, exact reconstruction gives K⊂K'. Let r be the true centered inradius of K. All shared silhouettes contain discs of radius sqrt(r²−t²). At trial t', every x with |x|≤sqrt(r²+t'²−t²) passes the shape test, because n·x≥t' implies ||P_n x||²≤|x|²−t'². These x lie in K' by the same exact characterization; one may take a common outer radius as large as needed. This larger ball contains a nonempty open subset beyond a supporting plane of K at distance r. Hence |K'|>|K|, contradicting a common calibrated unsupported volume. This is exact identifiability, not a claim of a stable volume-based calibration algorithm. The cap volumes after truncation are not the unsupported volume.

The cut must be the stipulated common height; arbitrary orientation-dependent adhesion offsets are a different inverse problem. The equilibrium interpretation recovers the convex support, not unstable bare surface free energies. No orientation coverage or calibration in microscopy is claimed unless the input hypotheses have been checked independently.

## Replay

Run `python3 check.py | cmp - replay.txt` for a sphere alias, touching-ellipsoid calibration, an explicit ellipsoid radial rejection, and a rational larger-ball volume witness.
