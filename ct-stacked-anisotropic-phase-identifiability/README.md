# Arbitrary distinct SPD phases: sharp stacked-material imaging rates

Research stage, author self-check. This extends the [registered stack spectral cutoff](../ct-blurred-stacked-layer-minimax/README.md) and the [C¹,¹ endpoint](../ct-stacked-c11-endpoint-imaging/README.md) from scalar phases to **any two distinct fixed real symmetric positive-definite conductivity matrices** A and B in three physical dimensions. It is an ideal periodic material model, not a measured anisotropic rock. The graph-stack and registration priors, known phase values, fixed positive gap and vertical modes 0 through p remain as before. The operator-norm illumination ambiguity has the same sharp Q^{−(2β−1)} hard-cutoff exponent and (log(1/δ))^{−(β−1/2)} Gaussian-noise exponent for noninteger β>1, and the sharp Q⁻³/log⁻³/² endpoint for C¹,¹. For the matching examples the class must allow small corrugations of a flat stack. The lower result selects a load depending on A and B, not every load.

## Upper bound and geometry data are unchanged

The p+1 vertical moment inverse is purely geometric. For a cell gradient E and current j=A_phase E, the first shape variation uses
```
S=(E·j) I−2 E jᵀ.
```
Inside each constant phase div S=0, by symmetry, curl E=0 and div j=0. The tangential component of S n is −2 E_tan j_n and hence has zero jump at a perfect interface. The scalar normal density is the jump in E·j−2 E_n j_n, a quadratic expression in the one-sided fields and normals. The [transmission Schauder theorem](https://arxiv.org/pdf/2008.06797#page=4) holds for fixed SPD coefficient matrices on the two sides, not only scalar multiples of identity. The normalized estimates, thin-strip Taylor remainder, and high-mode pairing therefore give the same upper proof. The endpoint frozen comparison also works unchanged: after flattening, the two coefficient matrices are Lipschitz on their respective sides, freezing them at the center need not make them proportional, and the homogeneous flat transmission estimate used for differences of frozen solutions holds for arbitrary constant SPD pairs. The Zygmund product and moment-inverse estimates then apply. No ordering A⪰B is required for this upper bound.

## A lower example for every distinct SPD pair

Use a flat stack and perturb just one interface from z=t to z=t+g(x), with x horizontal. Choose a macroscopic load e. In each flat phase the tangential component of the total gradient is the prescribed e_t, the normal component r_j is constant, and the normal current is common. Write j_j=A_j E_j, r_Δ=r_A−r_B and J_T=(j_A−j_B)_tan. For a fixed integer horizontal wavevector k₀≠0 let q₀=2πk₀, and put g=ε cos(m q₀·x). At this load the change has leading term
```
eᵀ(K(g)−K(flat))e =
 m ε²/2 · [γ_A γ_B r_Δ²− (q₀·J_T)²]/(γ_A+γ_B)
 + O(m² |ε|³ + m ε² exp(−c m)),
γ_j = sqrt( (A_j)_{zz} · q₀ᵀ S_j q₀ ),
S_j = (A_j)_{tt} − (A_j)_{tz}(A_j)_{zt}/(A_j)_{zz}.
```
Here the Schur complement S_j is positive definite. The constants are at fixed contrast, fixed direction k₀ and fixed flat layer gaps. The formula displays a normal-gradient-jump contribution of positive sign and a tangential-current-jump contribution of negative sign.

### Derivation of the symbol

Flatten the moving interface with w=g(x)χ_m(z), cutoff supported in a strip of thickness O(1/m), χ_m(t)=1. Let n be the positive vertical unit vector, q=∇w and q_n=n·q. The change of variables F=I+n⊗q pulls a phase tensor back to
```
(1+q_n) A_j − n⊗(A_j q) − (A_j q)⊗n
     + [qᵀ A_j q/(1+q_n)] n⊗n .
```
This identity follows by the rank-one inverse formula. The linear part acting on E_j is (q_n j_{j,T},−q_t·j_{j,T})−r_j A_j q. Its first energy contribution integrates to zero horizontally because g has mean zero. The direct quadratic energy is integral r_j² qᵀ A_j q. The optimizing first-order potential variation v minimizes the sum of its base energy, twice its pairing with the linear part, and the direct quadratic term. Complete the square by setting v_j^*=v−r_jw inside each phase. These residual potentials must have jump −r_Δ g at the one active interface, are continuous at other interfaces, and have the converse global continuity after restoring r_jw.

The vector (q_n j_{j,T},−q_t·j_{j,T}) is divergence-free in each flat phase. Integrating its pairing by parts leaves −integral (J_T·∇g) v_t at the active plane and no other boundary term. Substitute either residual trace there, since their difference is proportional to g and integral g J_T·∇g=0. Thus the remaining quadratic variational problem has a prescribed signed **potential jump** proportional to g and an **imaginary-mode linear driving** proportional to i(q·J_T) ĝ. It is not a planar reciprocity identity.

For a horizontal Fourier mode q= m q₀ the vertical energy in a layer with Dirichlet trace w_q is
```
integral (A_j)_{zz}|w_q' + i ((A_j)_{zt} q)/(A_j)_{zz} · w_q|²
       + qᵀ S_j q |w_q|² dz.
```
Multiplication by a unit-modulus exponential removes the cross term and does not change trace modulus. At the active interface, freeing the adjacent outer ends gives an impedance lower bound mγ_j tanh(m λ_j d_j), while setting those ends to zero and extending zero gives mγ_j coth(m λ_j d_j) as upper bound, with λ_j=√(q₀ᵀ S_j q₀/(A_j)_{zz}) and adjacent thickness d_j. Thus for fixed two active trace values, the energy is sandwiched between the independent diagonal costs m γ_j times their squared moduli with relative O(exp(−cm)) errors. The linear driving on the trace does not change in this sandwich.

For one complex mode take the cosine coefficient real without loss. The real traces are constrained by their real prescribed jump; minimizing their weighted squared magnitudes costs γ_Aγ_B r_Δ² |ĝ|²/(γ_A+γ_B) before multiplying by m. The imaginary traces have zero jump, and optimizing their common imaginary value against the imaginary linear drive subtracts (q₀·J_T)² |ĝ|²/(γ_A+γ_B). These two optimizations do not interfere; this also controls the effect of the exponentially small impedance brackets on the optimized minimum. Sum the two modes ±m q₀ for |ĝ|=|ε|/2. For the remainder, the pullback coefficient change is O(m|ε|) on volume O(1/m), its linear forcing is O(√m |ε|) in energy dual norm, its linearization error is O(m^{3/2} ε²), and its direct cubic energy is O(m² |ε|³). The variational expansion by completing the energy square gives the stated total error. Uniform ellipticity is used with fixed A and B throughout.

### Why a detectable load and wave always exist

If the normal row of A−B is nonzero, choose e with nᵀ(A−B)e≠0. Then r_A≠r_B: if they were equal, their average would be e_n, the two full gradients would equal e, and their normal fluxes would disagree. In the two-dimensional horizontal plane choose a direction perpendicular to J_T (any direction if J_T=0). The displayed numerator is strictly positive there. By continuity, rational directions nearby still have positive numerator; scale to a nonzero integer k₀. This uses at least two horizontal dimensions.

If the normal row of A−B vanishes, then for every e the flat gradient is constant E_A=E_B=e, and the current jump is (A−B)e, purely tangent. Because A≠B choose e with this tangent vector nonzero, then choose an integer direction k₀ not perpendicular to it. Now the numerator is strictly negative. These two cases cover all distinct SPD pairs; a common-eigenvector or common-principal-axis assumption is not used. Conversely, if (A−B)e=0, the constant field e solves the cell problem for every geometry, so a directional lower bound cannot be asserted for that particular load.

Choose ε=κ m⁻ᵝ (ε=κ m⁻² at C¹,¹), and compare m and 2m corrugations with the same ε and wave direction. The leading term differs by a nonzero multiple of m ε², with smaller remainder since β>1. Their height distributions agree, the other interfaces are unchanged, and their full phase-image Fourier difference vanishes below the first horizontal frequency m|k₀|. Gaussian blur and the midpoint argument from the scalar case therefore give the stated matching operator-norm rates. This is a construction-dependent directional witness, not evidence that every anisotropic phase pair changes all three eigenvalues.

As a separate data requirement, indices below p can fail for this transport class as well: repeat a flat pattern with vertical period 1/p and apply the same small horizontal-wave vertical translation to **every** endpoint, keeping phase thickness fixed at each horizontal location. All lower vertical modes including mode zero then agree with the flat pattern. The quadratic contributions above add over the 2p active interfaces, up to exponentially small coupling at high horizontal frequency: sever the adjacent halves of each separated slab by Dirichlet-zero or free-end conditions as in the one-interface sandwich. At interfaces with opposite orientations the jump and flux-driving signs reverse, leaving their squared contributions unchanged. Reflection/translation may make the data identical in more modes, but at least the lower continuous-cutoff obstruction survives. This is not a claim for unknown coefficient tensors or interface count.

## Replay and caveats

Run `sha256sum -c SHA256SUMS` then `python3 check.py | cmp - replay.txt`. The exact rational checks exercise both nonvanishing branches and the complex trace minimization identity. They are not physical data and do not independently verify the elliptic theorems. Relevant reference backgrounds include [Nevard–Keller rough-interface effective models](https://doi.org/10.1137/S0036139995291088) and the cited local transmission estimates. No publication-tier, device, or priority claim is made.
