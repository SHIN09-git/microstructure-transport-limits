# Thickness doubling resolves an arbitrary diffusion clock even with unequal Robin faces

Author self-check; not peer review, a measured material result or a fully general heating/trapping model. Combines [the four-thickness sharp mass-tail inverse](../robin-four-thickness-optimal/README.md), [the common-clock uniqueness proof](../robin-common-diffusion-clock/README.md), and [equal-face resonance-safe designs](../robin-doubling-tripling-nonresonance/README.md). Here sample preparation may be unknown; both normalized surface factors must be reproduced on every width, and laboratory evolution must be scalar spatial diffusion in one shared strictly increasing unbounded clock.

## Results
1. For any two positive finite asymmetric Robin ratios h_-,h_+, the **full** nonzero spectral gaps of slabs L and 2L are disjoint. In particular this covers every mass-visible mode, whether the two faces are equal or unequal. If the faces are unequal then all modes are mass-visible for some loadings, not only the even sequence.
2. Four mass traces at fixed distinct widths **including a doubled pair** identify the unordered face ratios and the arbitrary common diffusivity clock exactly. If one calibrated ratio of right/left outgoing flux is available at the tail on the first width, the two doubled widths suffice for the clock and the labeled face ratios. Under unknown loadings, three adaptively chosen mass-only widths cannot ensure exact recovery, already in the constant-diffusivity subfamily; see [the adaptive lower](../robin-adaptive-three-thickness/README.md).
3. For any fixed ratio h_+/h_-≠1, **tripling** can have a shared full, mass-visible spectral gap at some positive finite common exchange scale. This by itself does not construct a full clock collision at such a scale. It is not in conflict with tripling's resonance safety for the mass-visible *even* spectrum of equal faces.

These are exact identifiability claims, not conditioning guarantees with arbitrary loadings or finite instrumentation noise.

## Full-spectrum doubling proof
Use x_±=h_±L. Short-plate phases z_j solve
    z_j=jπ+atan(x_-/z_j)+atan(x_+/z_j), j=0,1,2,….
This includes odd-like modes: the endpoint condition quantizes the final phase by jπ plus the right boundary angle. It has one positive solution for each j by strict increase of the left-hand residual. In units of L⁻² the eigenvalues are z_j². On a plate mL the corresponding phases divided by m satisfy
    w_k=(k/m)π+(1/m) [atan(x_-/w_k)+atan(x_+/w_k)].
Put S(z)=atan(x_-/z)+atan(x_+/z) and interpolate Z_j(a)=jπ+a S(Z_j(a)), 0<a≤1. As in the equal-face case,
    ∂_a[Z_j(a)²] = 2 Z_j(a) S(Z_j(a)) / (1 + a Σ_± x_±/(Z_j(a)²+x_±²)).
This strictly increases with Z_j for fixed parameters: the numerator is a sum of positive increasing z atan(x_i/z), and the denominator decreases. Thus the gaps Z_j(a)²−Z₀(a)² strictly increase with a. In particular w_(mj)²−w₀²<z_j²−z₀². For m=2, if k≥2j+1 the right side of the w_k equation minus z at z=z_j is ≥π/2−S(z_j)/2>0, since S(z)<π. So w_k>z_j, and w₀<z₀; these gaps are strictly greater. There is no matching gap for any positive j. As before the two-sided margins are uniform over j if h_-L,h_+L stay in a fixed compact positive range: the lower-side margin is minimized at j=1 in the integral of the increasing a derivative, while the upper-side margin is at least z₀²−w₀². That does not ensure the spectral mismatch coefficients are visible with a given mass detector.

For mass visibility, integration of −φ''=k²φ gives k²∫φ=h_−φ(0)+h_+φ(L). With φ=cos(kx−θ_-), its endpoints are cos θ_- and (−1)^j cos θ_+ up to one common amplitude. For odd j the expression equals k(sin θ_-−sin θ_+); it vanishes exactly when h_-=h_+. For even j it never vanishes. “Visible” means the measurement functional is nonzero on the mode, not that every unknown initial loading excites it.

For m=3 compare k=3j+1. Scale h_-L,h_+L together at any fixed nonunit ratio. At zero exchange the normalized primary gap tends to j²π² while the long one tends to (j+1/3)²π², greater. At infinite exchange the full Dirichlet shift by one applies, so the difference normalized by π² tends to
    (j+2/3)²−(1/3)²−[(j+1)²−1] = −2j/3+1/3<0
for j≥1. By continuity there is a positive finite mean exchange scale with equality. Since the ratio stays unequal, both modes are mass-visible at that scale. 

## Assemble the inverses
For any unknown strict clock τ and nonnegative nonzero loading, log M_i(t)=−λ_i τ(t)+O(1), with λ_i its ground eigenvalue, and thus all ratios λ_i/λ_1 are observable. The four-tail theorem applies to these ratios by choosing an artificial positive scale D'=1/λ_1 for the true model and viewing λ_i/λ_1 as synthetic rates. The proven injectivity identifies h_-,h_+ unordered and also that artificial scale. There is no physical constant D assumption in this ratio step. The leading-gap proof for the clock applies to the asymmetric spectral series as well: its fixed-shift cosine eigenfunctions have uniformly bounded normalized sup norms (for large j use the length-L integral of cos² with an O(1/k_j) remainder), quadratically growing eigenvalues, strictly positive ground projection and strictly decreasing positive survivor. If instead the first-width late face split R is known, the original two-width proof uses only κ=sqrt(λ₁/λ₂), the width ratio and R, so identifies the labeled h's from the doubled pair; the common instantaneous factor D(t) cancels from simultaneous face fluxes. With the matching spatial operators now known, the doubled pair supplies the disjoint gap sets for the spectral-clock proof, which recovers τ including its zero origin. An exactly resolved common mass trace cannot distinguish face labels without a labeled control since reflection preserves the mass. Differentiation then recovers D(t) where a derivative exists, not a guarantee of pointwise stable differencing.

## Reproduce
python3 check.py verifies exact Neumann/Dirichlet endpoint inequalities and tests finite illustrative asymmetric gap comparisons. The full spectrum and inverse results are proved analytically.
