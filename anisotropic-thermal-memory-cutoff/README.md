# Anisotropic thermal memory: one cutoff set by two spectral gaps

Author-checked research note; not peer reviewed.

In a homogeneous halfspace, allow distinct normal and selected tangential conductivity multipliers κ_n, κ_t, each an instantaneous nonnegative constant plus a nonnegative Stieltjes relaxation measure, not identically zero. Each measure satisfies ∫(1+r)^{-1}dμ<∞. Let r_n,r_t be the slowest rates in their supports (∞ for a constant multiplier), and put r*=min(r_n,r_t). The prescribed normal heat flux / collocated temperature transfer at tangential squared wavenumber q is

    Z_q(s) = [κ_n(s)(Cs+qκ_t(s))]^{−1/2},         C>0.

Then Z_q is Stieltjes exactly for 0≤q≤q*, where

    q* = sup_{0<x<r*} C x / κ_t(−x).

An empty interval means q*=0; if both multipliers are constant q*=∞. Normal memory changes the available real spectral gap even though only tangential conductivity occurs under the supremum. The model allows distributed spectra and is not a device fit.

### Sufficient condition

At q=0, sκ_n(s) is complete Bernstein. For 0<q<q* choose x<r* with q<Cx/κ_t(−x) and approximate both measures by finite positive spectra, with the same test-point convergence and lower rate constraints as in the [scalar result](../continuous-thermal-memory-cutoff/README.md). In the finite case, the tangential factor H=Cs+qκ_t has its first two simple zero rates y₀,y₁ in (0,r_t) and y₀<x<y₁, by the first-interval maximum argument in the [finite scalar proof](../positive-exponential-thermal-memory-cutoff/README.md). Its remaining zero rates interleave with its pole rates: writing the tangent poles r_i, the order is y₀,y₁,r₁,y₂,r₂,…,yₙ,rₙ, where y_j for j≥2 is between the preceding pole and r_j. Consequently its upper-lip phase in its factored square root is π times (crossed zeros minus crossed poles): it is 0 before y₀ and either π or 2π after y₀. For constant κ_t there is one root y₀=qκ_t/C<x and phase π afterward.

The normal multiplier has upper-lip phase 0 or −π: its zeros interlace its poles in the opposite order, or it is constant. It has phase 0 all the way to x, since the first normal pole rate is above x. Thus the sum of the phases of κ_n and H is 0 before y₀, and 0, π or 2π afterwards. The upper-lip imaginary part of the reciprocal square root is nonpositive, so the cut density is nonnegative. To avoid root coincidences, perturb finite normal rates and positive weights generically (an arbitrarily small change), preserving the strict x inequalities. In particular each normal zero equation evaluated at one of the fixed tangential zeros is a nontrivial affine equation in the normal weights. If the normal multiplier is constant, no perturbation is needed. Distinct roots then have only integrable branch singularities, and the same Cauchy contour yields the Stieltjes representation. A finite limit constant is subtracted if needed at infinity. Removing the auxiliary perturbation, letting the quadratures converge, and taking q↑q* preserve the Stieltjes property by its pointwise closedness. This avoids any extra assumptions on coincident poles or thresholds.

### Necessary condition

If q>q* then on the real gap x<r*, K_i(x)=κ_i(−x)>0 and D(x)=qK_t(x)−Cx>0. Near r* from below, D stays bounded below by a positive constant (for r*>0 use (q−q*)κ_t(1), and for r*=0 use qκ_t(1) for x≤0 close to zero). A Stieltjes Z_q, analytic and real on this gap, must have all its measure at rates ≥r*. At any x₀<r* close to r*, put T=K_n Z_q(−x)² and use Taylor coefficients about x₀. They are nonnegative, D₀>0, D₁≥−C, and D_j≥0 for j≥2. The coefficient identity DT=1 gives T_j≤(C/D₀)T_{j−1} for j≥1 and D_j T₀≤C T_{j−1} for j≥2. Thus both T and D have Taylor radius at least D₀/C. But if r_n=r*, the bound T_j≥Z_q(−x₀)²(K_n)_j forces radius at most r*−x₀ by the normal mass arbitrarily near r*. If r_t=r*, D_j=q(K_t)_j for j≥2 independently forces the same upper bound. At least one contradiction holds as x₀ approaches r*. Neither measure is required to have a pole at its slowest rate.

### Exact check

Let C=1, κ_n=1/(s+1), κ_t=1/(s+3). The cutoff is 2, not the tangential-only maximum 9/4. At q=2, Z_q=sqrt((s+3)/(s+2)), with a positive density; the first tangential zero cancels the normal pole. At q=35/16 the tangential roots are still real with rates 5/4,7/4, but on x∈(1,5/4) the impedance has positive upper-lip imaginary part. The bundled checker verifies the exact factors and signs.

Replay: python3 check.py | cmp - replay.txt. No claim about off-diagonal conductivity, finite beam averages or real instrumentation.
