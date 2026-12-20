# Classical plane-elasticity translation gives exact frictionless indentation aliases for varying shear

Research draft, author self-checked; no independent review, experimental data, or new claim for the classical translation invariance. The stress-preserving mechanism is the [Cherkaev–Lurie–Milton plane-elasticity translation, Proc. R. Soc. A 438 (1992)](https://doi.org/10.1098/rspa.1992.0123). This note applies it to layered three-dimensional isotropic half-spaces under normal frictionless indentation: the exact boundary Fourier signature, including the one changed cross entry, delimits the [constant-shear special gauge](../indentation-constant-shear-gauge-cross/README.md). This is separate from the [fixed-reference first-order nullspace](../indentation-normal-lame-nullspace/README.md).

**Result.** There are depth-graded elastic half-spaces with both μ(z) and λ(z) materially different, identical entire normal surface compliance maps, and therefore identical normal pressure, indentation depth-load relations and contact sets under every uniquely posed frictionless normal indenter of the small-strain elastic unilateral model. The proof does not prescribe the contact region or linearize around it. Their longitudinal lateral readout under the same normal traction differs by a known offset per transformed parameter unit. Independent known shear modulus at even one depth disallows this particular gauge; no completeness claim for equivalence classes with fixed reference moduli is made. Frictional, finite-strain, dynamic and plastic contact are not covered.

## Per-mode translation and boundary formula

For each nonzero lateral wavevector, rotate the horizontal axis onto it. The static sagittal response is plane strain in (x,z); the transverse anti-plane mode decouples. At fixed k>0 use an Airy potential χ(z) exp(i kx) so
   
     σ_xx=χ″,  σ_zz=−k²χ,  σ_xz=−ikχ′

in amplitude notation. For plane strain cut from a 3D isotropic law, complementary energy density is
     
     A(z)|tr σ|²−B(z) det_H σ,
     A=(λ+2μ)/[8μ(λ+μ)],    B=1/(2μ),
     det_H σ=Re(σ_xx conj(σ_zz))−|σ_xz|².

This follows from ε=[σ−λ tr(σ) I/(2(λ+μ))]/(2μ) in the sagittal plane. Keep A(z) unchanged and translate B(z)→B(z)+c by a constant c small enough to preserve physically positive 3D moduli. Equivalently write G(z)=1/(8A(z)), μ_c=1/[2(B+c)], and λ_c=μ_c²/(μ_c−G)−2μ_c; starting uniformly away from μ=G and μ=4G ensures positivity for small c. This changes μ at every depth and generically changes λ.

For the mode, det_H σ=−k²[Re(χ′ conj χ)]′, so its depth integral depends solely on imposed surface traction, not the admissible stress field in the interior. Hence the minimizing complementary stress for every prescribed sagittal traction is unchanged (the energy loss is a constant on the admissible set). Let normal traction have amplitude N, longitudinal tangential traction amplitude iT. At z=0 outward traction gives χ(0)=N/k², χ′(0)=T/k. Thus the change in minimum complementary energy is −(c/k) Re(T conj N). With the standard half factor in the quadratic compliance form, the two diagonal compliances are unchanged, and the phase-calibrated cross compliance changes exactly by −c/k. Under pure normal load the latter is detected as the longitudinal lateral displacement change, in quadrature to the applied Fourier traction. Anti-plane compliance is not covered by the plane translation and can also distinguish the profiles. For variable B itself, integrating the determinant term twice shows the interior Airy stress functional uses B″ in addition to A, while B(0),B′(0) appear in boundary terms. A global nonzero affine slope would violate bounded uniform positivity on a full half-space; only the constant translation is used here.

## Consequence for moving contact area

Normal traction at any lateral position is synthesized mode by mode from its lateral Fourier transform. Because each rotated sagittal mode has the same C_N(k), the normal-displacement operator for normal pressure on the entire plane is the same for both layered 3D materials. The small-strain frictionless unilateral normal contact complementarity problem (nonnegative normal pressure, nonpenetration and zero product of gap and pressure, with no tangential traction) depends on the material only through this normal operator. Thus the *whole same variational problem* is solved for every indenter geometry and loading in this model. Wherever pressure/contact set is uniquely defined, they coincide, and otherwise the sets of admissible solutions coincide. This applies to moving contact areas without an extra infinitesimal/first-order argument. It does not imply equal lateral displacements, subsurface strains, or frictional response.

## A limited maximality statement at a homogeneous reference

This translation is the only uniformly bounded depth alteration that preserves **both the whole normal stress field for every normal Fourier load and the entire normal compliance curve** of a homogeneous reference. It is not a maximality theorem for boundary data alone. For a unit normal load the homogeneous Airy solution is χ=(1+kz)e^(−kz)/k². Integrate the determinant term in the depth functional twice; after discarding the fixed boundary terms, the Euler equation is
     
     (∂_z²−k²)[A(∂_z²−k²)χ]+(k²/2) B″χ=0.

Subtract the homogeneous equation while keeping the same χ. Since (∂_z²−k²)χ=−2 exp(−kz), comparison of the constant and linear powers of k yields δB″=4 δA″ and 2 δA′+z δA″=0. Thus δA is a constant plus a multiple of 1/z. Boundedness toward the surface forces that multiple to vanish; boundedness at infinity then makes δB constant as well. The energy of this same normal stress under a constant δA changes by δA times the strictly positive integral of |tr σ|², with no normal boundary term from δB. Equality of the normal compliance therefore forces δA=0, leaving only the constant B-translation. In particular an altered profile anchored to the homogeneous reference near the surface and at depth cannot be a same-stress exact alias of this type. This observation does not extend to two boundary-identical media that carry different interior stresses.

Run python3 check.py | cmp - replay.txt for exact translation invariants and the boundary-energy cross coefficient in a rational example.