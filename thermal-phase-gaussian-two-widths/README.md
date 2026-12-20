# Two calibrated Gaussian-beam phase spectra identify smooth thermal strata; finite scans do not

Author-side research note, not independently reviewed or experimentally validated. The forward model is the flat surface harmonic heat equation with Gaussian pump/probe weighting, as in [Cahill, Rev. Sci. Instrum. (2004), Eq. 9](https://doi.org/10.1063/1.1819431). [Schmidt, Cheaito & Chiesa (2009)](https://doi.org/10.1063/1.3212673) extract thermal properties in the homogeneous and thin-film setting; [the phase-only fitting paper](https://doi.org/10.1021/acsami.3c13658) treats a numerically constrained inverse problem and accounts for aggregate beam readout. The theorem below is nonparametric nonlinear uniqueness plus a separate explicit linearization and exact finite-data obstruction. It proves neither numerical reliability nor unique recovery for generally anisotropic layers or experimental scans.

## Setting and conclusions

Let κ(z), C(z) be positive bounded conductivity and volumetric heat capacity in a scalar isotropic stratified half-space, with positive lower bounds. For lateral squared angular wavenumber q≥0 and temporal Laplace variable s, let Z_q(s) be the boundary temperature response to unit inward flux of that mode. A possible zero-mass thermal contact resistance is R≥0, adding a constant to every modal impedance. The normalized readout at beam weight a>0 is

    H_a(s)=R+a ∫₀^∞ exp(−a q) Z_q(s) dq .

The angular-wavenumber convention absorbs fixed factors into a; in the model x-y Gaussian Fourier convolution, a is proportional to the sum of squared pump and probe radii. The normalization leaves the measured phase unaffected by any positive scalar beam gain. Heating, detection, and layers are planar; there is no unknown top film heat capacity, nonlocal heat exchange, or detector spatial drift.

- **Nonlinear uniqueness:** For two distinct known positive a, exact phase for each on any respective open band identifies bounded positive C² isotropic κ and C with bounded derivatives and the constant R, up to one global scale. A supplied limiting effusivity √(κ∞ C∞) fixes that scale. No analytic-in-depth assumption is used.
- **Linearization:** Near constant positive κ,C and any fixed R≥0, the two phase differentials are injective on bounded smooth perturbations with a fixed far reference, including an unknown variation of the contact. More generally the only null direction is common scaling (δκ,δC,δR) proportional to (−κ,−C,R). An explicit formula uses three temporal derivatives and a depth Laplace inverse.
- **Finite-sample failure:** Any finite selection of distinct (a,ω) complex readings, even if the experimenter has multiple beam widths, can be held exactly fixed near the uniform reference while changing the actual conductivity profile. This holds even for analytic depth profiles converging to that same known substrate, and even for known R. In smooth material classes one can place changes and compensators in separate prescribed depth intervals.
- **Uncalibrated width obstruction:** If a common width scale is unknown and the far diffusivity is not supplied, an additional exact depth dilation survives even with arbitrarily many beam spectra.

These are exact mathematical statements for the forward law displayed, not claims about estimates from a finite Gaussian beam scan.

## 1. Phase bands give Gaussian impedances up to one common multiplier

Each modal impedance is a Stieltjes function from the positive Neumann heat operator and a boundary trace. Gaussian mixing preserves the nonnegative spectral representation and the right-half-plane sector bound (the q integrals converge by comparison with the constant-coefficient equation). On the right closed half-plane

    |H_a(s)| ≍ R+(1+|s|)^(-1/2)

with constants depending on known a and the uniform material bounds. For real positive s this follows by comparison with κ,C constants and integration of (q+s)^−1/2; for complex s project the individual Stieltjes terms onto the center of their angular sector of width ≤π/2, as in the [mode-resolved companion](https://github.com/SHIN09-git/microstructure-transport-limits/blob/fbc0108aba2d8ba88d55bbd299318a5fa32c528e/thermal-phase-modal-identifiability/README.md). At s→0 the mixed H_a tends to finite positive real value: use dominated convergence in q with q^-1/2 near zero. Thus if true phase is equal on a band, the analytic ratio of the two candidates reflects evenly across the imaginary axis and the negative cut can be removed. It is bounded near zero and O(1+|s|^1/2) everywhere by reflection. Hence it is a positive constant. The same argument with real-analytic phase equality allows unknown constant phase offsets and linear delays per width, because true phase is bounded at infinity and tends to zero at the origin.

From H_a first remove the bulk-infinite-frequency limit R. Write Z_a=H_a−R. At large real s, √s Z_a(s)→g(0)^−2 independently of a; here g=(κ C)^(1/4) in travel-time depth. This is justified in §2, and shows that the two apparent independent multiplicative constants must be the same for two candidate materials. All the following reconstruction calculations use the gain-free curve g(0)^2 Z_a.

## 2. Nonlinear recovery from two Gaussian mixtures without an analyticity assumption

Use travel-time x(z)=∫₀^z √(C/κ), g=(κ C)^(1/4), p=κ/C in that coordinate, β=g'(0)/g(0) and Q₀=g''/g. For each q put V_q=Q₀+q p. The normalized impedance is

    W_q(T)=g(0)^2 Z_q(T²)=1/[m_q(T²)+β],     T>0,
    −ψ''+V_q ψ=−T² ψ,     m_q=−ψ'(0)/ψ(0).

By Schrödinger variational comparison, for real T large and q≤M log T, m_q(T²)=T+O((1+q)/T). The physical positive-real bulk impedance is O(1/T) for every q. Splitting q at a sufficiently large M log T shows that the first two terms of each Gaussian curve are g(0)^−2(T^-1−βT^-2), with error O(T^-3). In particular they recover β without knowing g(0) and confirm that the two positive phase-to-impedance multipliers for a pair of candidates must agree. Normalize each bulk curve by its leading coefficient. We now show that the two functions ∫ a e^-a q W_q(T)dq determine Q₀ and p for arbitrary bounded continuous Q₀ and p from the stated physical class.

### 2.1. A genuinely causal kernel, and control before mixing over q

Write V=V_q for one q, with |V|≤M_q and M_q≥1 chosen O(1+q). A Riccati/Simon-type causal Volterra kernel can be constructed directly as

    A(x,y)=V(x+y)−∫_(t,u≥0; t+u≤y)
                 A(x+t,u) A(x+t,y−t−u) du dt .

For completeness, iterating into full ordered binary trees, a term with n internal vertices has n+1 factors of V, integrated over one simplex with 2n free variables and volume y^(2n)/(2n)!. To see the simplex, at each internal vertex split its incoming interval length into its initial stem and its two child lengths; after recursively splitting, the n stem lengths and n+1 terminal lengths add to y. Recursive change of variables has Jacobian one. The depth argument of each terminal V is x plus its terminal length and the stems on its path. There are at most 4^n trees, yielding absolute convergence and the bound M_q exp(2√M_q y). Taking the Laplace transform L in y with kernel exp(−2T y) for T sufficiently large relative to √M_q, one obtains

    L A(x,·)=∫₀^∞ exp(−2T t)[V(x+t)−(L A(x+t,·))²] dt .

This equals m_q(T²,x)−T: the latter obeys the same integrated Riccati equation, with sup norm O(M_q/T) by real Dirichlet comparison. The integral equation is contractive on that bounded small-norm ball for T sufficiently large; alternatively compare the difference, using each sup bound O(M_q/T) and ∫exp(−2T t)dt=1/(2T).

Define B_q by

    B_q(0)=1,    B_q'(y)=−2β B_q(y)−2(A(0,·)*B_q)(y).

Here convolution is causal. Its Laplace transform gives W_q(T)=2 L B_q, for sufficiently large T depending on q. A uniform form of the local bounds used later follows by writing B=1−K*B, K(y)=2β+2∫₀^y A(0,t)dt. For α a fixed large multiple of 1+|β|+√M_q, the weighted L¹ norm of e^-αy K(y) is at most 2|β|/α+2M_q/[α(α−2√M_q)]≤1/2. Thus |B_q(y)|≤2e^αy, and its first and second derivatives obey bounds polynomial in 1+q times e^{C_b√(1+q)} for 0≤y≤b, by the differential equation (A is continuous). This is enough to take Gaussian averages on any finite y-interval, but NOT enough to interchange the unbounded y Laplace transform with q integration when T is fixed.

A **separate** spectral observation supplies that interchange. The Robin operator with boundary ψ'(0)=βψ(0) is nonnegative, since its form is

    ∫ [|ψ'−(g'/g)ψ|²+q p|ψ|²] dx
      =∫ [|ψ'|²+V_q|ψ|²] dx + β|ψ(0)|².

Its positive boundary-trace spectral measure μ_q satisfies W_q(T)=∫(T²+λ)^−1 dμ_q(λ), and ∫(1+λ)^−1dμ_q=W_q(1)≤C uniformly in q by the physical positive-real impedance bound. Therefore the **once integrated** kernel has the representation

    P_q(y)=∫₀^y B_q(t)dt
          = (1/2)∫ [1−cos(2 y√λ)]/λ dμ_q(λ),

with the quotient interpreted continuously at λ=0. Indeed the last integrand has Laplace transform 1/[2T(T²+λ)] before the factor 1/2, so both sides have transform W_q(T)/(4T) for sufficiently large T at each q; uniqueness of the Laplace transform identifies them. The spectral representation establishes 0≤P_q(y)≤C(1+y²) uniformly in q, by (1−cos(2y√λ))/λ≤C(1+y²)/(1+λ). Hence Fubini is valid for integrating the Gaussian average of P_q for **all** T>0. The measured normalized Gaussian bulk impedance (as a function of T) determines the entire averaged P_a(y)=∫ a e^-a q P_q(y)dq by Laplace uniqueness, and therefore determines its derivative B_a and B_a'' by the local differentiability estimates already proved. No modal separation from a single Gaussian curve is assumed.

### 2.2. A Volterra inequality makes two spots sufficient

For two material candidates let Δ denote differences, fixing the same β already recovered. On [0,b], for each q there is D_b(q) of size at most polynomial in 1+q times exp(C_b√(1+q)), such that

    |ΔA(0,y)−ΔV(y)| ≤ D_b(q) ∫₀^y |ΔV(t)|dt.

To prove this bound, use the tree representation and telescope the n+1 terminal factors. For n≥1 a chosen terminal's depth displacement is the sum of a nonempty proper subset of the 2n+1 simplex coordinates: its own length is included and some other leaf length is excluded. At subset size k its one-dimensional marginal has density t^(k−1)(y−t)^(2n−k)/[(k−1)!(2n−k)!], bounded by 2^(2n−1) y^(2n−1)/(2n−1)!. The other factors cost M_q^n. Summing this estimate with the factors 4^n(n+1), for y≤b, yields the stated D_b(q); the factorial leaves only exponential √M_q growth.

The same type of constant bounds both |ΔB_q(y)| and |ΔB_q'(y)| by ∫₀^y |ΔV|. For B first subtract B=1−K*B, use the same weighted contraction (take common α for the two V), and bound the L¹ norm of ΔK on [0,y] by a constant times ∫₀^y |ΔV|, using the estimate just proved. For B' use its direct equation and the two previous bounds. Differentiating the equation for B' then shows

    B_q''(y)=−2 V_q(y)+N_q(y),
    |ΔN_q(y)| ≤ D_b(q) ∫₀^y |ΔV_q(t)|dt .

Explicitly N_q=−2β B_q'−2(A(0,y)−V_q(y))−2(A(0,·)*B_q')(y); the convolution differences are bounded by the same integrated estimate and the local bounds on A and B'. Only a finite number of products of these bounds are required, still giving polynomial times exp(C_b√(1+q)), not exp(exp(C√q)).

Equality of the average B_a'' for two candidates now gives

    |ΔQ₀(y)+(1/a)Δp(y)| ≤ C_(a,b) ∫₀^y (|ΔQ₀|+|Δp|)dt,

because V_q=Q₀+q p and the first moment of q under a e^-a q is 1/a. All terms in the difference bound are integrable under the Gaussian weight by the growth bound just proved. The two distinct beam weights have distinct first moments. Inverting this fixed two-by-two system and applying Gronwall on arbitrary finite b gives ΔQ₀=Δp=0 everywhere.

The positive solution of g''=Q₀ g with β known is determined up to g(0). Then z=∫√p, κ=g²√p and C=g²/√p reconstruct both physical profiles up to that one global scale, fixed by g(∞)^2=√(κ∞ C∞) if known. The corresponding contact follows from the high-frequency limit of H_a. This argument applies to the stated C² material class; it makes no analyticity assumption on the depth profiles and no stability claim for the analytic/Laplace continuation. The classic single-mode A-amplitude and its wave-response relation are due to work of [Simon and Gesztesy](https://arxiv.org/abs/math/9809182) and [Avdonin & Mikhaylov](https://doi.org/10.1088/0266-5611/26/4/045009). The same comparison gives a finite-horizon conditional bound in the differentiated *causal* data: adding |Δβ| and the two ||ΔB_a''||∞ terms to the right-hand side controls ||ΔQ₀||∞+||Δp||∞ on [0,b] by Gronwall, with constants depending on prior bounds and the width gap. This is unrelated to stability of phase analytic continuation or Laplace inversion. The extension claimed here is recovery under **two Gaussian mixtures of boundary impedances** and the uniform q bounds needed for that mixing. Global exact single-width uniqueness in the nonparametric class is not settled here; §3 gives a sharp two-width statement at the differential level.

## 3. Explicit linearized inverse on the smooth class

Linearize at κ_0,C_0 constants and let t=s C_0/κ_0. Start with real t>0 and work in physical z. Define for r>0

    F(r)=∫ exp(−2√r z) δκ(z) dz,
    P(r)=∫ exp(−2√r z) (κ_0/C_0) δC(z) dz,
    G(r)=[P(r)−F(r)]/r,
    D_a(t)=−κ_0² δZ_a(s)/a.

At the homogeneous baseline γ=√(q+t), Z_q=1/(κ_0γ), and the derivative of the normalized Dirichlet admittance is ∫ exp(−2γ z)[(γ²+q)δκ+sδC]dz. Since δZ_q=−δY_q/(κ_0γ)², substitution r=q+t yields exactly

    D_a(t)=∫_t^∞ exp(−a(r−t)) [2F(r)+t G(r)] dr .

Define H_a^G(t)=∫_t^∞ exp(−a(r−t))G(r)dr, M_a=D_a'−aD_a, and J=M_a−M_b for two distinct widths. Differentiating the exponential Volterra integrals gives

    H_b^G=(J'−aJ)/(a−b),     G=bH_b^G−(H_b^G)',
    F=[H_b^G−tG−M_b]/2,     P=F+tG.

Here derivatives are in t. Laplace uniqueness for bounded profiles determines δκ and δC from F,P, and the formulas exhibit temporal differentiation through order three and an unbounded inverse Laplace step. In particular they do not promise uncertainty bounds for finite experimental frequencies.

For phase differential only (including possible δR), δ phase = Im(δH_a/H_a). In the right half-plane the bulk differential obeys |δZ_q|≤C/(q+|s|)^1/2 by the same homogeneous derivative exponent with Re√(q+t)≥c√(q+|s|). So δH_a/H_a is bounded near zero and grows at most like 1+|s|^1/2 at infinity, and holomorphic off the negative-axis cut. If its imaginary part vanishes on the open band, the same even extension gives a real constant c_a. For R>0, the large-s limit gives c_a=δR/R independent of a. For R=0, a constant quotient forces δR=0, and the large real s heat kernel localizes to z=0, so c_a=−(δκ(0)/κ_0+δC(0)/C_0)/2 independently of a. This last limit follows for each fixed q by the approximate identity with rate √(q+t), then by Gaussian dominated convergence. Subtract the common scaling perturbation (−cκ_0,−c C_0,cR), whose effect is exactly cH_a, and use the explicit linearized inverse. In a class with fixed far reference this scaling is excluded. The argument also excludes unknown linear/constant shifts in the differential phase: a linear shift would exceed the O(√ω) bound and the constant disappears at the zero-frequency limit.

### One Gaussian width has an infinite-dimensional linearized nullspace

Fix a>0 and take any smooth h supported in an arbitrary compact interval strictly away from depth 0. A nonzero choice gives the nonzero perturbation
     
    δκ = h/4−z h'/4−a h''/8,
    (κ₀/C₀)δC = 3h/4+z h'/4+a h''/8,       δR=0.

Indeed let H(t)=∫e^{-2√t z}h(z)dz and G=aH−H'. Then tG is the depth-Laplace transform at 2√t of (a/4)h''+(1/2)(zh)' by integration by parts. The F,P of these perturbations are (H−tG)/2 and (H+tG)/2. The true Volterra H_a^G equals H (both solve the same first-order equation and decay at infinity), giving M_a=−2F+H−tG=0. Decay then forces D_a=0 for all t>0 and by holomorphy for the entire complex response. The construction also works with decaying analytic h with h(0)=h'(0)=0. This is a nullspace even of **complex** single-width data, not solely phase, with fixed far reference. In particular within a compact positive frequency band the two nonlinear profiles ±ε in such a null direction are separated by order ε but their complex responses differ by O(ε³), by uniform Taylor expansion and cancellation of even terms in the ± comparison. This excludes any single-width uniform inverse Hölder exponent above 1/3 in those norms near the reference, not exact nonlinear one-width uniqueness.

## 4. Finite Gaussian measurements still admit exact alternate profiles

At the same constant background consider any finite distinct sample list (a_j,ω_j) with ω_j>0 and vary only C in the compensation. Up to nonzero factors independent of z, its complex Fréchet measurement kernel is

    z ↦ ∫₀^∞ exp(−a_j q) exp(−2√(q+t_j)z)/(q+t_j) dq,    t_j=iω_j C_0/κ_0.

All real and imaginary parts of these kernels are linearly independent on any open positive depth interval. Here is a direct proof, including repeated frequency and different spot size. A hypothetical real dependence induces a complex relation among the kernels at t and their conjugates, with conjugate weights, holding for all z>0 by real analyticity there. Group the terms by t. In a nonzero group, the function A_t(q)=∑_a d_{a,t}e^-a q is not identically zero because the a are distinct; by a Vandermonde argument it has a first nonzero Taylor order p_t at q=0. Let h_t=√t with Re h_t>0. The grouped integral then has leading asymptotic c_t e^-2 h_t z z^(-p_t-1) with c_t≠0. To verify it without a heuristic saddle, split at small fixed q_0; the rest decays exponentially faster because Re√(q+t) is strictly increasing in q; near zero substitute q=y/z and use dominated convergence with Re[2(√(q+t)−√t)]≥c q and derivative 1/h_t. The leading gamma integral is a nonzero constant multiple of h_t^(p_t+1). Now choose the slowest active decay (smallest |ω|); the two possible t are conjugates and have distinct oscillation signs. If Taylor orders differ the slower power cannot cancel. If they coincide, the sum of two distinct constant-frequency exponentials cannot be o(1), by averaging its squared absolute value over large intervals. Hence that group cannot be canceled by higher-|ω| groups. Contradiction.

The resulting finite real derivative onto the real and imaginary readings is surjective using just real heat-capacity controls in a disjoint depth interval. Analytic dependence of the finite response maps on these finite control parameters follows from complex coercive thermal resolvents and dominated differentiation of the Gaussian integral. One can check the domination directly by comparison of rotated forms at ω>0 and q≥0: the normalized trace resolvent is bounded by C/(q+ω)^1/2, and its derivative with respect to bounded coefficient perturbations gives the same bound for each finite derivative in a small coercive neighborhood. Vary conductivity in a target interval and compensate heat capacity using the implicit function theorem; both supports remain fixed in the smooth class. For real-analytic profiles approaching the same far reference, approximate the compactly supported heat-capacity controls by Gaussian convolutions on the line and restrict to the half-line. They converge uniformly to the controls, are real analytic and decay at infinity, and preserve invertibility. Take a separate small nonzero analytic decaying conductivity perturbation, for example a localized Gaussian. The compensations still exist, and exact matching holds in the real-analytic class itself, although their supports are no longer strictly disjoint. The contact R is held fixed throughout. This is a finite-data exact counterexample, not only a small singular value.

## 5. Positive lower frequency cannot uniformly see arbitrarily deep thermal changes

This instability occurs even in the analytic subclass, not just the observation that a reconstruction algorithm contains derivatives. On a homogeneous reference retain κ and R and perturb C by a fixed small analytic Gaussian of amplitude A centered at depth L, e.g. C_L=C_0+A e^{-(z-L)^2}. All physical coefficients have common bounds and far limits, and the sup-norm heat-capacity change is |A| for every L. For every fixed ω_min>0 and each fixed positive width the full phase curve on ω≥ω_min nevertheless changes by at most C e^{-c L} for large L (constants depend on ω_min and prior bounds).

For a mode q use the symmetric unit-Neumann resolvent identity δZ_q(iω)=−iω∫ (C_L−C_0)u_L u_0, with baseline u_0=e^{-γz}/(κ_0γ), γ=√(q+iω C_0/κ_0). The rotated coercivity estimate gives ∥u_L∥_2≤C(q+ω)^-3/4: the boundary trace satisfies |u(0)|²≤2∥u∥_2∥u'∥_2, so its functional norm for the form ∥u'∥²+(q+ω)∥u∥² is O((q+ω)^-1/4). For z<L/2 the Gaussian factor is ≤e^{-L²/4}, and for z≥L/2, Re γ≥c√(q+ω) gives the decaying tail. Hence

    |δZ_q(iω)| ≤ C(q+ω)^-1/2 [e^-L²/4+e^-cL√(q+ω)].

Weight by the Gaussian in q and divide by the common lower bound for |H_a| in §1. For ω≥ω_min the resulting relative impedance change is exponentially small uniformly; the phase difference obeys the same bound. Without a depth restriction there can be no uniform sup-norm stability from even infinitely many exact-frequency inputs bounded away from zero with nonzero error. This is not a finite-depth noise estimate.

## 6. Unknown width-scale gauge and limitations

If the common scale of a is unknown, keep g(x) fixed and set p_new(x)=λ p_old(x), a_new=λ a_old for any λ>0. Then Z_new,q=Z_old,λq and the Gaussian integral is unchanged after changing variable λq. The resulting physical depth scales by √λ while κ and C get opposite reciprocal factors. The far effusivity does not break that gauge, though a known far diffusivity or independent spot-size calibration can. No institutional journal rank or acceptance is inferred from these mathematical results.

The checker includes the exact Volterra algebra, a rational two-width diagonal test, and an independent numerical Gaussian quadrature of a smooth nonconstant profile with explicit decaying solution. In that diagnostic g(x)=tanh(x+c), tanh c=1/2, p=3, for which V_q=−2sech²(x+c)+3q and ψ=exp(−ux)[u+tanh(x+c)] with u=√(T²+3q). The high-frequency Gaussian coefficients check the orientation and scaling, not an experimental fit or robustness test.

    sha256sum -c SHA256SUMS
    python3 check.py | cmp - replay.txt
