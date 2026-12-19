# Logarithmic obstruction to stable depth recovery from complete spatial spectra

Author-side analytical research note; no peer review or experiment. We show a logarithmic **lower bound on any inverse stability modulus** in a buried-depth profile class, even with complete spatial spectra at each of any fixed finite number of real temporal Laplace parameters or ordinary harmonic frequencies. A second bound persists uniformly over the entire closed temporal right half-plane, including all ordinary AC frequencies. This is not a matching inverse upper bound and does not claim exponential instability as a general new inverse-problems phenomenon; see [Mandache (2001)](https://doi.org/10.1088/0266-5611/17/5/313) and the different settings in [Koch, Rüland and Salo](https://arxiv.org/abs/2012.01855). Here we give a direct stratified, positive-conductivity construction with no changing orientation, no anisotropic gauge, all real spatial frequencies, and simple explicit depth shielding. See [three-band registration](../stratified-three-band-registration/README.md) for the identifiability result and limitations of registration-stage stability.

## Statement

Take any fixed finite list of temporal parameters with Re s_j≥0, including s_j≥0 real and s_j=iω for ordinary harmonic frequencies, and a homogeneous known positive substrate with tangential conductivity t_0 exceeding normal conductivity n_0 (the other fixed orientation is analogous), and common positive known permittivity e_0. Keep the normal conductivity and permittivity fixed everywhere. Vary only tangential conductivity by smooth perturbations entirely inside one known depth interval [D,D+L], D,L>0. For any fixed positive integer r, impose uniform positive bounds, the same orientation gap, and bounded derivatives through order r. In a nontrivial neighborhood of the baseline there are pairs of profiles, for n=1,2,3,…, with
```
||σ_t,1−σ_t,2||∞ ≥ c (1+n)^(−r),
max_j sup_(k>0) |Y_j,1(k)/k−Y_j,2(k)/k| ≤ C exp(−c' n).
```
The same exponential conclusion holds with the raw Y instead of Y/k after adjusting constants. Thus at known deterministic data error δ, some admissible inverse ambiguity is at least c''[log(C'/δ)]^(−r) for small δ. At one real Laplace band exact full admittance can already identify σ_t in this restricted problem (normal coefficient known, one string inverse), so the instability does not come from the multi-coordinate synchronization or exact gauge ambiguity. It prevents Hölder stability in these metrics; no matching logarithmic upper exponent is claimed.

## 1. Exact cancellation of a long transfer jet

At each s let N=n_0+s e_0 and T(z)=σ_t(z)+s e_0. In the scaled state (u,J) with J=−Nu'/k, motion **backward in depth** obeys the first-order system with generator k[[0,1/N],[T,0]]. The transfer from D+L to D, B_s(k), is given by its time-ordered product series, an entire matrix function of k. If the matrix norm of the generator divided by k is bounded by A uniformly over the class and the chosen finite bands, its Taylor tail after order n is bounded by Σ_(m>n)(|k| A L)^m/m!. The dependence of every finite Taylor jet on the coefficient is continuous, by its iterated integral formula. At real k>0 and real s, all matrix entries are nonnegative and diagonal entries at least one. Complex s will use amplitude monotonicity instead.

For m=4Jn if all J bands are real (or m=8Jn permitting complex bands), choose m+1 disjoint translated positive smooth bumps on subintervals of equal length ℓ=L/(m+1), each bump with height one. Multiply each bump by a parameter x_i and a common amplitude a=c₀ℓ^r. On the boundary of the cube ||x||∞=1, this perturbation family stays in the fixed derivative/positivity priors for sufficiently small c₀. The cube boundary is antipodally homeomorphic to S^m. Map x to the real coordinate vector of the first n nonconstant Taylor coefficients of all J transfer matrices (padding zero coordinates if necessary; split complex entries into real and imaginary components). Borsuk–Ulam gives x and −x with exactly the same transfer jets through order n. The corresponding profiles differ by 2a in sup norm. Their buried intervals and the scale of their C^r regularity do not change as n grows.

For |k|≤(n+1)/(4e A L), a factorial bound and geometric-tail summation give
```
||B_s,1(k)−B_s,2(k)|| ≤ 4·4^(−n−1).
```
This uses matching of the actual nonlinear transfer jets, rather than dropping quadratic coefficient effects in a Born approximation. It is an existence result; the checker below does not search for the antipodal witnesses.

## 2. Conversion to boundary data, with no high-mode escape

Let β=√[(n_0+s e_0)(t_0+s e_0)] be the normalized admittance below the buried interval. At its top the normalized admittance is
```
F=(B_21+B_22 β)/(B_11+B_12 β).
```
For complex temporal s, take q=√(T/N), β=Nq at the homogeneous substrate, with the passive branches. The same formulas for B and F apply. Because N is constant in depth and Re(T/N)>0 (both coefficients have positive real parts and imaginary parts of the same sign), the decaying solution has (|u|²)''=2|u'|²+2k² Re(T/N)|u|²≥0. Its magnitude is thus nonincreasing in depth. In evaluating the input ratio with bottom amplitude normalized to one this gives |B_11+B_12 β|≥1, also for complex s. Moreover for the unit-potential solution at any boundary, the coercive variational estimate with trial exp(−kz) gives ∫(|u'|²+k²|u|²)≤Ck. The complex flux identity
```
Y=∫[N|u'|²+k²T|u|²]
```
then bounds |Y/k| uniformly, with its real part positive and imaginary part of the same sign as Im s. This also applies at the top of the buried interval. Thus small changes in the transfer matrix control changes in the normalized admittance with bounded constants.

For the **low wave numbers**, take B_s(k) in the jet construction to transfer all the way from D+L to the surface through the common overlayer (rather than starting at D). The same proof works with A(D+L) in the cutoff. Equivalently multiply the buried transfer by the fixed known transfer above it. The finite map still takes values in the same dimension and no lower denominator problem occurs.

For the **high wave numbers**, if F is the input normalized admittance at D, put R=(F−β)/(F+β) and Z=exp(−2k qD). Then the surface admittance divided by k is β(1+RZ)/(1−RZ). Both F and β are in the same open right quadrant (the real case is on the positive axis), so |R|<1; q has positive real part. Consequently
```
|Y_s(k)/k−β| ≤ 2|β| exp(−2k D Re q)/(1−exp(−2k D Re q)).
```
Uniformly above the linear-in-n cutoff from the low wave-number proof this is exponentially small for the fixed bands. Combining the two regimes gives the theorem. Multiplying by k preserves exponential decay with a weaker c', both below and above the cutoff. Sending δ→0 by choosing n proportional to log(1/δ) proves the inverse-modulus lower. The argument does not suppress arbitrary low-wave-number information by burial alone; that is where the exact transfer-jet cancellation is needed.

## 3. Even a continuum of temporal parameters is logarithmically ill-conditioned

The same setup admits a stronger observation model: Y_s(k) known for every k>0 and every complex s with Re s≥0, under the same ideal nondispersive coefficients. There are pairs with profile difference at least c(1+n)^(-2r) while the sup data difference over this whole set is at most C exp(−c'n), for either Y_s or Y_s/k. In particular the raw data still cannot admit a Hölder inverse. The exponent 2r in this lower bound comes from matching a polynomial jet in two variables, not from a claim that this is the optimal full-data logarithmic exponent.

Use the scaled state (u,−u'/k). Motion backward has generator (k/N_s) times the 2×2 matrix with off-diagonal entries N_s and T_s(z), diagonal zero. Since N_s stays constant with depth, its factor can be pulled out of every product. Order j of the k transfer expansion is therefore N_s^(−j) times a matrix polynomial in s of degree at most j, with real coefficient matrices. Match all coefficients of these polynomials for j=1,…,n, including the transfer through the common overlayer. There are at most
```
4 Σ_(j=1)^n(j+1) = 2n(n+3)
```
real constraints. The same antipodal bump construction matches them, with width and amplitude of orders n⁻² and n^(-2r), respectively. This is identity of the transfer jet for all complex s, not a finite interpolation error in temporal frequency.

For completeness, even though |N_s| is unbounded on the half-plane, the following bounds are uniform for the unscaled electrical response. Write Q_s=T_s/N_s=1+(σ_t−n_0)/N_s. The stated fixed positive orientation gives Re Q_s≥1, and |Q_s| has a universal bound over s in the closed right half-plane for the prior class. In the k-generator divided by k the only perturbation is ΔQ_s=Δσ_t/N_s. The norm of the difference of a pair of j-fold ordered products, multiplied by |N_s|, is bounded by j A^(j−1)||Δσ_t||∞ for a uniform per-factor bound A. After integrating over depth and using matching through n, the transfer difference multiplied by |N_s| has tail bounded by a constant times Σ_(j>n) j (A(D+L)k)^j/j!. With a sufficiently small linear-in-n cutoff in k this is exponentially small. The input state below the interval has normalized ratio −u'/ku=q_s=√Q_s at the known substrate, uniformly bounded. The denominators have modulus at least one by amplitude monotonicity, and the input ratios are uniformly bounded by coercivity of the equation with Q_s. Thus the same exponentially small bound holds for the difference after multiplying that ratio by |N_s|, which is precisely the electrical Y_s/k difference.

For high k the known overlayer again acts by the same reflection formula, now with amplitude scaled by q_s rather than β. For an input ratio G_j=−u_j'/k at the top of the buried interval, normalize u_j there to one. The Wronskian relation gives
```
|G_1−G_2| ≤ k ||Δσ_t||∞ |N_s|^(−1) ||u_1||₂ ||u_2||₂
          ≤ C ||Δσ_t||∞ / |N_s|.
```
The L² factors are O(k⁻¹/²) by the same uniform coercivity. Here Re G_j≥1 by the energy identity and the half-line unit-boundary inequality; Im G_j has the same sign as Im Q_s, and hence the same sign as Im q_s. The reflection coefficient R_j=(G_j−q_s)/(G_j+q_s) has |R_j|≤1 and its pair difference is bounded by C|G_1−G_2|. Also Re q_s≥1. In the reflected difference, multiplying by |N_s| now cancels the explicit 1/|N_s|, leaving C||Δσ_t||∞ exp(−2kD) above the cutoff (the reflection denominators stay bounded away from zero there). Thus high spatial and high temporal frequencies do not remove the obstruction even in the raw admittance norm; multiplying by k still preserves an exponential cutoff bound. This remains a mathematical acquisition model, not a model of finite-band instruments or dispersive dielectric media.

## Reproduction

Run `python3 check.py | cmp - replay.txt`. The rational replay checks conservative tail constants and the dimension/width numbers in a unit-depth illustrative example with n₀=2,t₀=5,e₀=3, s=0,1,2, D=L=1 and profile amplitude ℓ/10 for r=1 (coefficient derivative constants depend on the chosen normalized bump). It does not construct experimental profiles or reconstruct admittance from instrument signals.
