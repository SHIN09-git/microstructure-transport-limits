# A carrier-fraction blind manifold survives self-consistent space charge

Author-checked research note; not peer reviewed. It tests whether the [electroneutral blind contact manifold](../symmetric-miec-contact-identifiability/README.md) is merely an artifact of neglecting dielectric displacement. In the ideal linearized two-carrier Poisson–Nernst–Planck circuit below, it is not. The three-rail framework is classical; see [Jamnik and Maier](https://doi.org/10.1039/B100180I) and [Bumberger, Nenning and Fleig](https://doi.org/10.1039/D4CP00975D). This is a precise subfamily of that class and makes no claim about any particular measured material.

### Model

Let uᵢ,uₑ be the electrochemical rail potentials, φ the electrostatic potential, and U_j the two terminal voltages. For real Laplace s>0, use the quadratic energy (with no 1/2 in this convention)

    ∫ [σᵢ uᵢ′² + σₑ uₑ′²
        + s ε φ′² + s cᵢ(uᵢ−φ)² + s cₑ(uₑ−φ)²] dx
      + Σ_j [Gᵢ,j(U_j−uᵢ,j)² + Gₑ,j(U_j−uₑ,j)²].

The positive constants c_i are the differential charge storage coefficients in this linear model. Variation in φ gives Poisson's equation; variation in rail potentials gives diffusion plus storage. Fix φ at the external terminal potentials, or use an independently calibrated linear electrostatic boundary form that depends on φ and U but not on the relative carrier potential below. Terminal admittance is the minimized quadratic coefficient for a unit voltage difference; the equality extends analytically to the common frequency domain. All current terms including dielectric displacement are retained.

### Exact decoupling

Fix aggregate S,C,ε and endpoint conductance sums G_j. For any fraction t∈(0,1) set

    σᵢ=tS, σₑ=(1−t)S,
    cᵢ=tC, cₑ=(1−t)C,
    Gᵢ,j=t G_j, Gₑ,j=(1−t)G_j.

Using W=(1−t)uₑ+t uᵢ and v=uₑ−uᵢ, the energy splits into an observed block

    ∫ [S W′² + s ε φ′² + s C(W−φ)²] dx
        + Σ_j G_j(U_j−W_j)²

and a homogeneous unforced relative block

    t(1−t){ ∫[S v′²+s C v²]dx + Σ_j G_j v_j² }.

All cross terms cancel by the matching of the three fractions. The relative mode is exactly zero under electrical terminal excitation. The first block is independent of t and may still exhibit *genuine electrostatic frequency dependence*. Therefore for any two distinct t values (not necessarily rail swaps) the full impedance agrees at every length and frequency, even though bulk labeled partial conductivities, storage splits, and partial contacts differ. This holds for fixed aggregates and a spatially constant share t; if the shares vary in space, derivative terms couple the blocks.

### Near the balanced manifold

Write b_c=cᵢ/C and a_j=Gᵢ,j/G_j, keep their sums fixed and hold t fixed. The observed block is still unchanged even when b_c or a_j differ from t. The cross terms are proportional to t−b_c in chemical storage, and a_j−t at each contact. Eliminating v gives the observed-block Schur correction −B D_rel^{-1} Bᵀ, where B is linear in these mismatches. For fixed s>0 near the balanced configuration, the coercive relative form D_rel stays uniformly invertible, so that correction is quadratic in the mismatch size in the form norm. The full admittance, and impedance where nonzero, have the same second-order invisibility locally. The claim can be made uniform on compact positive-real s intervals, not a uniform control at infinite frequencies or arbitrary noisy complex data.

Constraints on the individual charge-storage coefficients or controlled selective contacts can remove this alias; truly ionic-blocking contacts do not satisfy 0<t=a_j. The result rules out the unqualified inference that observing displacement or a dielectric arc always determines carrier fractions. It does not apply to nonlinear polarization, side reactions or a changing equilibrium.

Replay: python3 check.py | cmp - replay.txt, an exact rational coefficient check with two fractions and two electrode conductance sums.
