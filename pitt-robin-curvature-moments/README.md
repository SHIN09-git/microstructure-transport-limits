# Which boundary-curvature integrals appear in an ideal Robin PITT trace?

Analytic model note, author self-check. [Van den Berg and Gilkey's heat-content asymptotics](https://www.sciencedirect.com/science/article/pii/S0920563201016103) and related Robin heat-content literature establish that boundary geometry enters local short-time coefficients. This note gives a self-contained positive-real boundary-layer derivation in the electrical normalization of the [shape-independent PITT calibration](../pitt-shape-independent-robin-calibration/README.md), and constructs matched-area/volume examples to separate the measured geometric moments. We do not claim the heat coefficients as new mathematical invariants or that a real electrochemical trace measures them under unverified interface assumptions. Common isotropic D,k, full accessible surface, fixed Robin step, identical volume capacity and smooth geometry are assumed.

## Two shape-sensitive coefficients

Use a C^5 particle boundary and regular inward tube, with outward principal curvatures κ_j, positive on a convex sphere. Let H=Σκ_j and |II|²=Σκ_j². In the notation W(z)=s times the Laplace transform of normalized current at s=z²,
```
W(z)=B0−B1/z+B2/z²−B3/z³+O(z^(−4)),
B0=k A/V,     B1=k² A/(V sqrt D),
B2=k³ A/(VD)−(k²/(2V)) ∫ H dA,
B3=k^4 A/(V D^(3/2))−(k³/(V sqrt D)) ∫ H dA
             +(k² sqrt D/V) ∫ [H²/8+|II|²/4] dA .
```
Hence after calibrating k,D and A/V, the exact ideal model at the next two orders recovers the signed total mean-curvature integral per volume and one quadratic curvature combination per volume. In three dimensions the latter integrand is 3H²/8−K_G/2, K_G Gaussian curvature. Its integral can be separated into squared-curvature energy and topology only with an additional independent constraint (Gauss–Bonnet gives ∫K_G=2πχ boundary). An unknown accessible subset, rate varying across facets, or sharp corners can change the expansion and is not inferred by these moments.

## Boundary-layer proof with a controlled remainder

Set ζ=z/sqrt D, α=k/D. The scaled concentration transform F satisfies (−Δ+ζ²)F=0 and −∂_d F+αF=α at the exterior d=0. In the inward tube write J(p,d)=∏(1−dκ_j(p)), q=∂_d log J=Δd (so q(p,0)=−H), and use P=J^(−1/2), S=q'/2+q²/4, q' denoting derivative in d. The radial conjugation identity for η is
```
(-∂_d²−q∂_d+ζ²)(exp(−ζd) P η)
  = exp(−ζd) P [2ζη'−η''+Sη].
```
It follows by P'/P=−q/2. Put h(p,d)=−(1/2)∫_0^d S(p,r)dr. In a fixed width tube a cutoff equal to 1 near 0 defines the approximate solution
```
F_app(p,d)=a(p) exp(−ζd) P(p,d) [1+h(p,d)/ζ],
a(p) = α/[ζ+α−H(p)/2+S(p,0)/(2ζ)].
```
It obeys the Robin boundary condition exactly for large ζ, because P'=H/2 at zero and h'=-S/2 there. The radial leading terms cancel by 2h'+S=0, leaving O(ζ^-2) in sup norm after multiplication by a=O(ζ^-1). Tangential Laplacian terms also give O(ζ^-2): derivatives of a at a fixed boundary are O(ζ^-2), P−1 and its tangential derivatives to order two are O(d) uniformly, and sup d exp(−ζd)=O(1/ζ). The h factor is uniformly C² in tangential variables with h(p,0)=0. C^5 regularity on the compact boundary ensures all these chart and tube constants; cutoff derivatives are supported away from the boundary and contribute exponentially small errors. Extending by zero into the remaining interior now gives an O(ζ^-2) global elliptic residual. Apply comparison to F−F_app with the positive and negative constants O(ζ^-4), whose operator size is O(ζ^-2) and homogeneous Robin supersolution/subsolution signs are correct. Thus F's boundary trace equals a+O(ζ^-4) uniformly.

At zero q'=-|II|², so S(0)/2=H²/8−|II|²/4. Expand a:
```
a = α/ζ − α(α−H/2)/ζ²
       + α[α²−αH+H²/8+|II|²/4]/ζ³ +O(ζ^-4).
```
Inserting this into W=k(A−∫F)/V gives the coefficients printed above (using the physical z). The asymptotic remains valid for finitely many independent smooth particle components with common bounds.

## Two exact geometric controls

All moments below refer to ideal separate spheres, radii in one consistent unit; sphere volume, area, and signed total mean curvature are (4π/3)r³, 4πr², and 8πr. Its quadratic curvature integral in B3 is 4π independent of radius.
- **Same count, volume and area; different B2.** Compare 57 spheres of radius 2 plus 11 of radius 4 with 26 spheres of radius 1 plus 42 of radius 3. Both counts are 68, both ∑r²=404 and ∑r³=1160, but ∑r differs by 6. At any common k,D, the first population minus the second has B2 gap −9k²/580.
- **Same volume, area and signed mean curvature; different B3.** Compare six spheres of radius 2 plus one of radius 4 with four spheres of radius 1 plus four of radius 3. Both ∑r=16, ∑r²=40, ∑r³=112; counts 7 versus 8. Their first B0,B1,B2 match exactly but B3 differs by −3k²sqrt(D)/112. This example is matched only in the stated geometric moments and does not separate topology from squared curvature in general nonspherical materials.

## Replay

`python3 check.py | cmp - replay.txt` checks both matching constructions by exact rational moment arithmetic, and verifies the smooth expansion against exact sphere and cylindrical radial transfer traces in large positive Laplace coordinate. The cylinder calculation is a longitudinally invariant sanity model, not a bounded end-capped cylinder with corner singularities.
