# Two Gaussian thermoreflectance phase curves identify strata and an unknown thin thermal sheet

Author-checked research note, not independently reviewed, not instrument validation. This extends [the two-width nonlinear thermal result](https://github.com/SHIN09-git/microstructure-transport-limits/blob/f3776cc5db5c5bfe6a28451de247e79b93001fcf/thermal-phase-gaussian-two-widths/README.md) to a surface transducer with positive areal heat capacity and tangential sheet conduction, separated from the bulk by an unknown constant contact resistance. A thermal sheet is not a finite-thickness metallic film; the reduction to this model must be justified separately for a real experiment. The [Gaussian FDTR forward setting of Cahill](https://doi.org/10.1063/1.1819431) and the [metal transducer in the GaN–diamond phase-fitting example](https://doi.org/10.1021/acsami.3c13658) motivate the model; we do not invert its measured data or claim that their transducer behaves as a sheet over the full scan.

## Model and theorem

The substrate is an isotropic, depth-dependent positive C² pair κ(z),C(z), bounded above and below with bounded derivatives. The surface unit source is applied to, and temperature is read from, the same zero-thickness sheet. Its areal heat capacity C_s>0 and in-plane conductance K_s≥0 are unknown constants. An unknown R≥0 is a series contact resistance with no heat capacity. For squared lateral wave number q and complex Laplace frequency s, the modal sheet impedance is

    S_q(s) = [s C_s+q K_s+1/(R+Z_q(s))]^-1,
    S_a(s)=∫₀^∞ a exp(−a q) S_q(s)dq,

where Z_q is the bare substrate unit-flux impedance. Two distinct *known* weights a, and exact S_a phase on an open positive harmonic-frequency interval for each, determine κ,C,C_s,K_s,R up to the global scale (κ,C,C_s,K_s,R)↦(cκ,cC,c C_s,cK_s,R/c). Known limiting bulk effusivity sets the scale. The proof works for both ideal contact R=0 and any finite R>0, and distinguishes them. It is not a uniform stability statement when R is small, when the widths coincide, or with finite/noisy data.

## 1. Phase recovery and the thin sheet's boundary constants

For q fixed the substrate-plus-sheet is a positive self-adjoint form in the substrate heat-capacity space plus the sheet mass C_s. For R>0 the energy adds q K_s times squared sheet temperature and (1/R) times the squared sheet-to-substrate temperature jump. For R=0 the form instead enforces equality of sheet temperature and substrate trace. The source/readout trace on the sheet is collocated, so S_q has a positive Stieltjes representation; Gaussian averaging preserves it. This also follows by the positive heat balance of the displayed circuit. For real s≥1 the normalized average is comparable to 1/s: the C_s s term gives the upper bound, and a fixed finite q interval gives the lower bound using Z_q(s)≍(q+s)^−1/2. Near s=0, dominated convergence follows from S_q(s)≤R+Z_q(s) and the integrable q^-1/2 behavior, with positive limit. The usual Stieltjes sector projection transfers these comparisons to Re s≥0. Applying the even-reflection quotient proof in the companion thus recovers each S_a up to a constant. The leading term S_a(T²)~1/(C_s T²), common across widths, shows their constants must agree, and supplies the scale-free curves C_s S_a. Unknown frequency-independent phase offsets and linear delays can be eliminated in exact identifiability by the same low-frequency and bounded phase argument.

Work now in normalized units C_s=1, i.e. replace κ,C,K_s by κ/C_s,C/C_s,K_s/C_s and R by C_s R. We denote the scaled quantities by the same letters. In thermal travel-time x write z_0=g(0)^−2, β=g'(0)/g(0), and W_q(T)=Z_q(T²)/z_0. As in the no-sheet companion, W_q=T^-1−β T^-2+O((1+q)T^-3) uniformly for q≤M log T. We list the first identifying high-frequency coefficients of S_a(T²) (normalize leading coefficient one).

If R=0:

    T^-3:   −1/z_0,
    T^-4:   1/z_0² − K_s/a − β/z_0 .

Hence the two widths determine positive z_0, K_s and β. If R>0:

    T^-3:   0,
    T^-4:  −(K_s/a + 1/R),
    T^-5:   z_0/R²,
    T^-6:   E_a[(q K_s+1/R)²] − z_0 β/R² − z_0²/R³ .

Here E_a averages q exponential with rate a (first moment 1/a, second 2/a²). Thus two widths determine R,K_s,z_0,β in the normalized units and distinguish this case from R=0. These formulas follow by direct expansion of the modal rational impedance. To justify after mixing, split at M log T and use S_q≤1/T² on the large-q part. On the remaining part the polynomial q error bounds in the lower-power expansions are integrable uniformly against the Gaussian, so provide the actual asymptotic coefficients. The result is an exact distinction, not a practical near-zero-R resolution threshold.

## 2. Causing the unknown sheet to cancel without treating a Gaussian average as a single mode

Compare two candidates with the same now recovered normalized sheet constants, z_0 and β. For each q let D=T²+q K_s and write Δ for difference. The exact modal identity is

    Δ S_q(T²)= z_0 ΔW_q(T) / [(1+D(R+z_0 W_q,1))(1+D(R+z_0 W_q,2))].

To recover the bulk causal Volterra leading terms from this identity, the factors must be smoothed before mixing over arbitrarily large q. Here are the exact normalized factors and bounds. Let L denote the Laplace transform in y with exponential exp(−2T y), and B_q,i the companion's bulk causal kernel, W_q,i=2 L B_q,i. If R>0 introduce

    F_q,i = R T² / [1+D(R+z_0 W_q,i)]
          = [1+qK_s/T²+1/(R T²)+(z_0/R)W_q,i(1+qK_s/T²)]^-1.

If R=0 introduce instead

    F_q,i = z_0 T / [1+D z_0 W_q,i]
          = [T W_q,i +1/(z_0 T)+qK_s W_q,i/T]^-1.

Each denominator is exactly 1+L k_q,i(y) for T sufficiently large depending on q. In the first line use L(4y)=1/T² and W_q,i=2L B_q,i. In the second, use T W_q,i=1+L B_q,i', 1/T=L(2), and W_q,i/T=4L(1*B_q,i). With weight exp(−α y) and α a sufficiently large constant times (1+√q), the kernels k_i have norm ≤1/2, since q/α² can be made small uniformly, the companion gives |B_i|≤2 e^{α₀y} for α₀=O(1+√q) and the weighted B_i' norm is O(|β|/α+(1+q)/α²). The latter follows directly from B_i'=−2βB_i−2 A_i*B_i and the companion's A amplitude bound. Choose α≥2α₀ and increase its constant as needed for the fixed positive parameters. Hence

    F_q,i=1+L f_q,i,    f_q,i =∑_(n≥1)(−1)^n k_q,i^{*n}.

In particular the f_i have weighted L¹ norm ≤1. The weighted L∞ norm of the convolution series is also finite with at most polynomial (1+q) growth: bound the first kernel in weighted sup norm via the companion bounds and all remaining kernels in weighted L¹, and sum the geometric series. Thus f=f_1+f_2+f_1*f_2 has, on any finite y-interval, integrable Gaussian bounds polynomial in q times exp(C√(1+q)), not exp(Cq) with an arbitrary coefficient.

Let d=4 if R>0 and d=2 if R=0. The displayed exact difference identity now reads

    Δ S_q(T²) = c_* T^-d · 2 L[Δ B_q+ f_q*Δ B_q],

with known positive c_* depending only on the equal boundary constants (z_0/R² if R>0, 1/z_0 if R=0). For each q this identity holds in a high-T half-line. The sheet positive boundary-trace Stieltjes measure also gives a companion once-integrated inverse kernel P_q^s(y) (the factor (1−cos(2y√λ))/(2λ)), polynomially bounded in y uniformly in q because S_q(1)≤1 after normalization. The high-T identity for fixed q therefore identifies its difference exactly as a constant times I^(d+1)[ΔB_q+f_q*ΔB_q], where I is ordinary antiderivative from zero: L I=(2T)^−1 L. This avoids writing a high-frequency modal expansion as though it held uniformly over all q in one integral.

For equal measured S_a, Laplace uniqueness applied to the Gaussian average of the once-integrated sheet kernels (spectral polynomial bound) and then d+1 ordinary derivatives on each finite y-interval (the local Gaussian bounds above) gives E_a[ΔB_q+ f_q*ΔB_q]=0. Differentiating twice more is legitimate and uses ΔB_0=ΔB'_0=0 because β agrees (the subscript 0 here denotes y=0, not q=0). Thus the convolution correction becomes f_q*ΔB_q''. The bare kernel identity of the companion is

    ΔB_q''(y)=−2[ΔQ₀(y)+q Δp(y)]+error_q(y),
    |error_q(y)|≤D_b(q)∫₀^y(|ΔQ₀(t)|+q|Δp(t)|)dt,

for y≤b and D_b(q) polynomial times exp(C_b√(1+q)). The added f_q convolution with ΔB_q'' is of the same history-only type, using a locally bounded f_q and the leading pointwise ΔV_q followed by its integral. Therefore the exact same two-by-two Gronwall comparison holds: the two averages have principal coefficient ΔQ₀+Δp/a, and their difference must vanish. This determines Q₀,p without any assumption that the unknown depth profiles are analytic, via the sheet measurement itself.

Recover normalized g from g''=Q₀g with already identified z_0=g(0)^−2 and β. Then z=∫√p, κ=g²√p and C=g²/√p. If physical limiting effusivity is given, its ratio to the normalized limiting g² fixes the physical C_s, hence K_s and R in original units. No direct subtraction of a Gaussian-averaged coating model is used.

## 3. Controlled forward relation to a homogeneous finite film on a bounded band

A finite homogeneous coating of thickness d, cross-plane conductivity κ_n, in-plane conductivity K_s/d and volumetric heat capacity C_s/d has the sheet behavior plus a computable bias for small ε=d/κ_n. The bulk and the contact beneath the coating remain fixed. No assumption about the actual experimental coating parameter values is made. With Y=1/(R+Z_q), D=C_s s+q K_s, and H(j)=tanh(j)/j, the exact coating transfer matrix gives its input impedance

    S_(ε,q) = [1+ε Y H(√(ε D))]/[Y+D H(√(ε D))].

Here cosh(√(εD)) and sinh(√(εD))/√(εD) are the two finite-thickness transfer functions from the constant-coefficient film equation. This formula preserves the physical units of the sheet; C_s is not set to one in this section. On any fixed nonzero bounded frequency band, for fixed positive widths and uniform coefficient bounds,

    E_a[S_(ε,q)] = E_a[(Y+D)^−1]
                 + ε E_a[Y/(Y+D)+D²/(3(Y+D)²)] + O(ε²),

uniformly as ε→0. On the positive real Laplace line the first-order coefficient per q lies in [1/3,1], since with u=Y/(Y+D)∈[0,1] it is u+(1−u)²/3. That real-axis positivity does not imply a signed harmonic phase bias.

For the uniform proof, on q such that ε|D|≤η with fixed sufficiently small η, expand H=1−εD/3+O(ε²|D|²). The complex numbers Y and D both lie in the closed first quadrant for positive imaginary frequency (and are nonnegative real on the positive Laplace line), giving |Y+D|≥c(|Y|+|D|); the perturbed denominator stays uniformly comparable. Elementary rational expansion has error at most C ε² |D| in this region: all discarded denominator remainders have factors |D|³/|Y+D|² or |D|⁴/|Y+D|³, and the numerator contributions are no larger. Gaussian averaging bounds the q moment of |D|. The excluded q tail is exponentially small in 1/ε if K_s>0 (empty for K_s=0 and a fixed bounded band with sufficiently small ε). For this tail, the exact physical coating impedance is a Stieltjes function. For positive real s removing the film's in-plane and storage terms lowers its Dirichlet energy and hence increases impedance to ε+R+Z_q(s). Sector comparison bounds its magnitude at iω by a constant multiple of that value at s=ω. The leading sheet impedance and its bias are also bounded there. This justifies the tail estimate without applying the small-ε series at arbitrarily large q. On a fixed frequency band with positive normalized sheet response this expansion yields O(ε) closeness of phase. It is a forward approximation, not a uniform inverse material error bound.

The checker tests the high-frequency boundary parameter formulas with exact rational series for a normalized synthetic bulk. The causal proof is analytic, and the controlled film limit is an idealized forward estimate, not a fit to measured metals.

    sha256sum -c SHA256SUMS
    python3 check.py | cmp - replay.txt
