# A spherical diffusion electrode and a planar multiscale one can have exactly the same complete linear spectrum

Author-checked research note, not independently reviewed, not an experimental claim. In the positive parallel diffusion-time model of [Song & Bazant, PRL (2018), Eq. 1 and Table I](https://doi.org/10.1103/PhysRevLett.120.116001), and using their [classical particle geometry kernels](https://doi.org/10.1149/2.023301jes), a monodisperse spherical particle population has exactly the same full diffusion admittance as a specified positive dyadic mixture of reflecting planar films. The total active surface area, active volume and chemistry/diffusivity can be identical. Indeed, even replacing only half the active surface by a planar contribution gives a finite exact alias with nonzero minimum size. This is non-identifiability when the kernel geometry is not given, not a refutation of DDT identification within a chosen, independently known geometry. A calibrated additional kinetic law or a controlled bulk nonlinearity can break this alias, with explicit analytic signatures below.

## 1. Physical normalization and exact positive alias

Consider constant positive diffusivity D with the same imposed concentration on all exposed surfaces, independent particles in parallel, and report the sum of inward diffusive fluxes. The unexposed back surface of a film is reflecting (no flux); sphere and long cylinder have regularity at the center and the cylinder is radial (its end contributions are not included). Common factors from linear concentration-to-potential conversion are suppressed and assumed the same. In real or complex Laplace frequency s set k=√(s/D) with the passive branch. For active area A and length ℓ, the admittance kernels are

    planar:      (A D/ℓ) P(kℓ),    P(x)=x tanh x;
    sphere:      (A D/ℓ) S(kℓ),    S(x)=x coth x−1;
    cylinder:    (A D/ℓ) C(kℓ),    C(x)=x I_1(x)/I_0(x).

These formulas follow by solving the 1D slab, radial 3D sphere and radial 2D cylinder diffusion boundary problems. They are normalized as admittances, not by mixing impedances in series. For the sphere ℓ is its radius; Aℓ/3 is its volume, whereas a film's volume is Aℓ. The correspondence remains true for every frequency in the closed right half-plane (at zero use limits).

The hyperbolic double-angle identity gives P(x)=S(2x)−S(x). For a sphere population of radius L and area A, set, for j≥1,

    ℓ_j = L/2^j,    A_j = A/2^j  (therefore τ_j=ℓ_j²/D=(L²/D)/4^j).

The positive planar admittance series is (A D/L)∑P(kL/2^j)=(A D/L)S(kL) exactly, by telescoping and S(y)=O(y²) near zero. The exposed areas sum to A and the planar volumes sum to A L/3. This also maps an arbitrary positive sphere area measure to an exact planar area measure by taking the same dyadic splitting under the integral. For finite stop N replace the tail by *one sphere-radius class* L/2^N with area A/2^N. The original sphere class and the mixture of N planar classes and the residual sphere class are still exactly indistinguishable, with finite nonzero minimum length and matching A,V. For instance one planar class of area A/2 at L/2 plus one spherical class of area A/2 at L/2 already suffices. Geometry classes represent positive area fractions; the mathematical ensemble does not require integer particle counts.

If all classes must be planar and finite, take the first N planar classes and a last film of area A/2^N and thickness L/(3·2^N). This retains the same A,V. For x=kL, its dimensionless admittance differs from S(x) by 3P(y/3)−S(y), y=x/2^N. This is O(y⁴) at zero (equal low-frequency capacity), and uniformly bounded at large |y| in the passive sector |arg y|≤π/4 (equal leading high-frequency Warburg coefficient). Thus the absolute difference on a fixed bounded frequency band is O(16^-N). More globally the relative difference is O(2^-N) uniformly on the passive sector away from zero, extended continuously at zero. Indeed |S(x)|≳min(|x|²,|x|), by its positive partial-fraction series below and the sector projection bound; divide C min((|x|/2^N)^4,1) by this lower bound. The number of decades added as N increases corresponds to ever smaller planar film sizes; no manufactured hierarchy is claimed.

A common first-order homogeneous bulk sink preserves the identity by shifting s for every particle by the same reaction rate (when the boundary reference is the same). A common lumped circuit outside the entire parallel diffusion block cannot distinguish identical diffusion admittances. By contrast, a kinetic resistance applied **separately to each surface branch** must not be commuted through the parallel sum.

## 2. What one full linear spectrum can still distinguish

**Known pure slab geometry.** Within positive finite area measures on ℓ>0, the full ideal slab spectrum uniquely determines the area-weighted length distribution at known D. For positive real k, normalize by Dk, giving ∫tanh(kℓ)dA(ℓ). With r=log k its derivative is convolution (up to reflection) of the pushforward area measure on log ℓ with K(r)=e^r sech²(e^r). This integrable kernel has Fourier transform holomorphic for Im ξ>−1, as is seen from ∫₀^∞u^(-iξ) sech²u du. It is not identically zero (value one at zero), thus its real zeros are isolated. A continuous Fourier transform of the difference of two finite measures must vanish off these isolated points and hence everywhere. Differentiation under the finite measure uses boundedness of K; ordinary Fourier uniqueness gives the claim. In particular the dyadic planar measure is the *only* pure planar representation of the sphere within this model; any different chosen discrete radii are not exact substitutes. The relation for homogeneous radius moments is M_p^planar=M_p^sphere/(2^(p+1)−1) for p>−1 when finite. Thus direct independent information about a size moment that is not merely A or V can break the match.

**If planar elements have a known positive length floor.** At positive real k their high-frequency deficit from DkA is at most 2D kA exp(−2kℓ_min). For a pure spherical mixture with the same known A,V, each deficit equals A_i D k[1/(kR_i)−2/(e^(2k R_i)−1)]. The bracket is at least 1/(1+kR_i) since e^(2t)−1≥2t(1+t). Jensen thus gives a deficit at least D kA/(1+3kV/A), even if the spherical radii themselves have no positive floor. This supplies an explicit positive-real-frequency separating condition; it is an ideal Laplace-data bound, not a guarantee at a finite practical AC frequency.

**Cylinder and slab pole constraints.** The positive Stieltjes spectra of each dimensionless admittance divided by x² are 2∑(x²+λ_n²)^−1, with λ_n=π(n+1/2) for planar, π(n+1) for sphere (n≥0), and j_(0,n+1) for cylinder; the last uses the [Bessel product and zero asymptotics](https://dlmf.nist.gov/10.21). After changing radius, each pole generator is divided by ℓ in the k variable. Positive mixing cannot cancel spectral support: equality to a discrete target forces almost every positive component to have all its poles in the target, by uniqueness of the Stieltjes measure. No rescaled Bessel-zero sequence can lie in a single arithmetic progression: the spacing tends to a positive fixed step, so lying in a lattice would force the index spacings eventually constant, but the nonzero 1/n correction to j_(0,n)=π(n−1/4)+1/[8π(n−1/4)]+O(n^-3) forbids an exact affine tail. Conversely no full unbounded fixed-spacing arithmetic progression is contained in the Bessel zeros: the consecutive source points' target-index spacings tend to the fixed spacing divided by π, so are eventually constant, and the same nonzero correction forbids it. Therefore a monodisperse cylinder is NOT reproducible by any positive planar or spherical mixture, and no monodisperse sphere or slab is reproducible by any positive cylindrical mixture. A monodisperse slab cannot be reproduced by a positive spherical mixture, since doubling the first pole of any spherical component would produce an even rather than odd multiple of the target slab's fundamental pole generator. These statements concern the separate pure geometry families; they do not classify all positive mixtures in which several geometries are already present.

## 3. A controlled local kinetic law or bulk nonlinearity separates the exact pair

**Known identical local specific kinetic resistance.** If the local per-area diffusion admittance is y(s), apply a known r>0 shared by every interface via y↦y/(1+r y) before area weighting. Then the low-frequency expansion is y−r y²+..., and y(s)=s V/A+O(s²). This introduces a second-order difference for the exact dyadic pair, because the sphere has ∑A_i(V_i/A_i)²=A L²/9 versus A L²/7 in the slab ensemble. Thus Y_sphere−Y_planar=[2r A L²/63]s²+O(s³). This is not the result of inserting a common series resistance outside the parallel array. If a kinetic resistance is not known independently or is allowed to differ by component, no identifiability claim follows.

**Second harmonic with calibrated bulk diffusivity derivative and prescribed concentration.** Instead set local surface kinetics to the original fixed Dirichlet concentration for all particles, and vary only bulk diffusivity D(c)=D[1+η c+O(c²)] at the common reference c=0, with known η≠0. Give the shared boundary input amplitude ε e^{s t} and denote by Y_2(s) the coefficient of ε² e^{2s t} in the total flux (complex Fourier convention with no hidden factor-of-two for a real cosine). Reflecting sides remain reflecting. Let v_s solve (−DΔ+s)v_s=0 with Dirichlet value one on the exposed surface. At second order set w_2=c_2+η v_s²/2, so that (−DΔ+2s)w_2=sη v_s² and w_2=η/2 on the active surface. Green's identity against v_(2s) gives

    Y_2(s) = (η/2) Y_linear(2s) − sη ∑particles ∫ v_(2s) v_s² .

This is the concentration-to-flux harmonic, **not** the galvanostatic voltage harmonic of a full-cell nonlinear EIS experiment. [Prior second-harmonic equivalent circuit work](https://doi.org/10.1149/1945-7111/ad15ca) explains why additional interfacial nonlinearities matter. If diffusion is linear and the only nonlinearity is a common imposed surface potential-to-concentration function, the entire time-domain input/output system of the two aliased ensembles remains identical at that boundary; nonlinear drive alone would not distinguish them.

Let τ,σ,χ be the successive solutions (−DΔ)τ=1, (−DΔ)σ=τ, (−DΔ)χ=σ with zero active Dirichlet boundary and reflecting inactive boundary. Near s=0, v_s=1−sτ+s²σ−s³χ+O(s⁴). The expansion is uniform after summation over the dyadic components by the length ceiling L and the volume bound; one can use the sup-norm positive inverse with operator norm bounded by max τ on each domain. Then

    v_(2s) v_s²=1−4sτ+s²(5τ²+6σ)
                      −s³(10χ+14τσ+2τ³)+O(s⁴).

Because Y_linear(s)=s∑∫v_s exactly, the full linear match gives equal sums of ∫1,∫τ,∫σ,∫χ. Self-adjointness gives ∫τ²=∫σ and ∫τσ=∫χ, so the first visible difference in Y_2 is 2η s⁴ times the difference of the sums of ∫τ³. The explicit torsion functions in a sphere and in a reflecting slab are (L²−r²)/(6D) and (ℓ²−z²)/(2D), respectively. Integrating with the proper radial/planar measure gives

    ∫τ³ for the sphere population = 2 A L^7/(8505 D³),
    ∑∫τ³ for the dyadic slabs = 2 A L^7/(8925 D³).

Thus the second harmonic difference is

    Y_2,sphere−Y_2,dyadic =
       4η A L^7/(D³) (1/8505−1/8925) s⁴ + O(s⁵),

a nonzero coefficient under the stated controlled nonlinearity. For the finite exact mixed alias stopped at N, multiply that coefficient by 1−2^-8N. The high order in frequency makes low-frequency numerical distinction potentially very hard; no instrument resolution or actual electrochemical identification is claimed.

The checker verifies the rational geometry and harmonic coefficients, and numerically replays the dimensionless complex-frequency alias with a finite exact sphere tail. This does not fit published electrode data.

    sha256sum -c SHA256SUMS
    python3 check.py | cmp - replay.txt
