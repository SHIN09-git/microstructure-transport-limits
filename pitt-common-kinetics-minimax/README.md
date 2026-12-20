# A sharp logarithmic resolution limit for finite-kinetics particle-size mixtures

Model theorem and author-side replay; not an instrument or battery calibration result. [Li et al.](https://doi.org/10.1016/j.electacta.2012.04.050) give the finite-kinetics spherical forward problem. [Malifarge et al.](https://doi.org/10.1149/2.1591714jes) study how size dispersity and porous electrodes affect PITT analysis. Our [exact identifiability note](../pitt-robin-common-kinetics-identifiability/README.md) does not give stable distribution inversion. The [known-common-Biot result](../pitt-log-time-sharp-resolution/README.md) is a different mixing model with log-time convolution. Here particles have **common dimensional D and k**, variable Biot number, and the noise is a deterministic uniform bound on the normalized deficit. The standard approximation/moment-matching strategy has broad antecedents, e.g. [Han, Jiao and Weissman](https://proceedings.mlr.press/v75/han18b.html); the model-specific ingredient is a stable transfer of Lipschitz tests through the changing Robin spectrum.

## Statement

Let λ=√D/R have an arbitrary active-volume probability on a known interval [l,u] with 0<l<u<∞. Let a=k/√D lie in a known compact subinterval of (0,∞); it may itself be unknown. Observe the whole normalized remaining-deficit curve Q(t), t≥0, with deterministic absolute sup error ε. The minimax error in first Wasserstein distance for recovering the distribution of λ is of order 1/log(1/ε) as ε decreases to zero. Constants depend on the stated compact priors and the units chosen for time. No density, finite mixture, or smoothness is required. The lower bound holds even for known a on that prior. Without independent geometric calibration this is not an inference of the dimensional size R, D, or k alone.

## Robin spectrum and inversion of Lipschitz tests

In the unit radial coordinate the transformation from concentration to r times concentration reduces the spherical equation to the one-dimensional operator associated to the form

    E_λ(v) = λ² [∫₀¹ |v'|² − |v(1)|²] + aλ |v(1)|²,     v(0)=0.

Both brackets are nonnegative (the first by Cauchy–Schwarz). Its simple eigenvalues s_j(λ)=λ² α_j² follow from α cot α=1−a/λ, taking α_j in ((j−1)π,jπ). The per-particle deficit is ⟨e^(−t A_λ) v₀,v₀⟩/‖v₀‖² with v₀(r)=r, hence Σw_j(λ)e^(−t s_j(λ)) with nonnegative weights summing to one. The first weight is strictly positive and smooth (the first radial sine and v₀ are positive). Smoothness of the eigenvalues and weights on compact intervals follows from the nonvanishing derivative of α cot α and the explicit normalized sine eigenfunctions.

For μ the particle law, define the spectral law σ=∫Σw_j(λ)δ_(s_j(λ)) dμ(λ). Then Q is its Laplace transform. To recover a unit Lipschitz test g of μ, subtract g(l), extend g from [l,u] to [l,U] for U>u with bounded Lipschitz norm, set g(U)=0, and set it zero for λ≥U. There is a bounded Lipschitz function ψ, zero on [s_1(U),∞), such that

    ∑ w_j(λ) ψ(s_j(λ)) = g(λ),       l≤λ≤u.

To see this, min–max for the form gives s_1(λ₂)≥(λ₂/λ₁)s_1(λ₁) for λ₂≥λ₁; in particular s_1 is Lipschitz invertible on [l,U]. Construct ψ downwards by
     
    ψ(s_1(λ)) = [g(λ)−∑_(j≥2)w_j(λ)ψ(s_j(λ))]/w_1(λ).

Only a fixed finite number of modes can enter below the cutoff, since s_j(λ)≥l²(j−1)²π². Every nonfirst call increases the spectral argument by at least min_[l,U](s_2−s_1)>0; one can use half that minimum as slab width. Thus construction terminates in a uniformly bounded number of slabs. On the top slab the higher terms vanish and continuity holds at the cutoff since g(U)=0. On every lower slab the formula is Lipschitz using previously constructed values, with agreement at the shared endpoints by the same formula. Extend ψ constantly below s_1(l). All bounds are uniform for a on a compact positive prior, by compactness and the displayed eigenvalue bounds. This is a finite test recursion, not a stable inversion of the entire spectral measure in total variation.

## Upper bound from integer-time data and two calibration transforms

For the preceding test, x↦ψ(−log x) on [0,1] is uniformly bounded Lipschitz: it vanishes near x=0 and has bounded log derivative factor elsewhere. Jackson polynomial approximation gives a degree N polynomial with sup error C/N and uniformly bounded sup norm. Its coefficient ℓ¹ norm in monomials is ≤C·8^N: expand in T_j(2x−1), with coefficients individually bounded by twice the sup norm. The ℓ¹ norm of these shifted polynomials is (T_j(3)≤(3+√8)^j) by the alternating coefficient signs (or use the recurrence and the looser bound 7^j), then sum. Integrating x^j against the pushforward of σ under x=e^(−s) gives exactly Q(j). Thus for two curves with common a and uniform discrepancy E, all unit Lipschitz particle tests differ by at most C(1/N+8^N E). Choosing N proportional to log(1/E) and using Kantorovich duality proves the claimed modulus. When a is supplied only O(log(1/ε)) integer-time deficit values are needed for this upper bound. Selecting any prior-consistent distribution yields the minimax upper estimate; this does not bound computing cost.

If a is unknown, use W(z)=z²[1−z²∫₀∞e^(−z²t)Q(t)dt]. The squared-root-frequency expansion from the [exact note](../pitt-robin-common-kinetics-identifiability/README.md) is W(z)=B₀−B₁/z+O(z⁻²), uniformly on the priors, B₀=3a Eμλ>c and B₁=a B₀. Uniform curve noise gives error at most ε z² in each transform. Estimates 2W(2z)−W(z) of B₀ and 2z[W(2z)−W(z)] of B₁ give a clipped a estimate with error O(ε^(1/4)) at z=ε^(−1/4). Approximating the physical forward curve at that a changes Q by O(ε^(1/4)) uniformly: for uptake U=1−Q at the individual sphere field level, β₂≥β₁>0 gives U_β₁≤U_β₂≤(β₂/β₁) U_β₁ by parabolic comparison. The second bound follows because (β₂/β₁)U_β₁ has the correct bulk evolution and a larger boundary source under the β₂ Robin operator. Each uptake field lies in [0,1] and β_j=a_j/λ. Apply the known-a modulus with effective noise O(ε^(1/4)), which preserves the logarithmic order. The two transform observations here are computed from a whole-curve oracle; they are not two time reads.

## Matching lower bound, including all times

Fix any a in the permitted interval. The per-particle deficit is holomorphic in λ in a fixed complex neighborhood of [l,u], uniformly bounded by one for all real t≥0. Indeed on the region Re λ²>0, Re λ>0, the form above on the common Sobolev domain has nonnegative real part, is closed sectorial and holomorphic (polarize the two nonnegative quadratic forms), locally uniformly coercive in the derivative norm. The associated semigroups are contractions for real t and holomorphic in λ, by [Vogt and Voigt's holomorphic forms theorem](https://arxiv.org/abs/1707.00923). Pairing with the same fixed v₀ yields the uniform bound. Choose an ellipse of Bernstein parameter ρ>1 inside this region around the support interval. The degree N−1 truncated Chebyshev series approximates the kernel uniformly in t with error Cρ^(−N), by the Cauchy coefficient bound on that ellipse.

Set λ=m+h cos θ, h=(u−l)/2, θ∈[0,π]. Compare probabilities with densities (1±cos Nθ)/π in θ. Their λ moments agree through degree N−1 by trigonometric orthogonality, hence their whole curves differ by at most Cρ^(−N). Their Wasserstein distance is exactly

    (2h/(π N)) ∫₀^π |sin(Nθ)| sin θ dθ ≥ c h/N.

The integral stays bounded below by integrating full periods of |sin(Nθ)| on [π/6,5π/6]. Choose N proportional to log(1/ε) so the midpoint of the two curves lies within the noise ball of both. The two-distribution argument completes the lower bound. These are nonnegative measures (indeed densities in λ, with endpoint singularities allowed by the model); this does not prove the same rate under a smoothness or finite-atom prior.

## Replay and exclusions

Run `python3 check.py | cmp - replay.txt`. The checker verifies the polynomial orthogonality identities, a quantitative lower-bound example, and the two-transform cancellations. It is not a PDE solve. No finite acquisition window, white noise, porous-electrode correction, assay of accessible area, or published experimental PITT replay is claimed.
