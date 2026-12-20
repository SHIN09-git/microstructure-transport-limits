# Several intrinsic viscoelastic rates: exact atoms, isolation intervals and a total-mass identity

Author-checked research note; not peer reviewed. This extends the [one-rate result](../common-viscoelastic-rate-spectral-mass/README.md) in quasistatic periodic or compatible-space homogenization. It uses a positive internal-variable realization rather than interpreting band overlap as an experimental pole fit.

Let C₀ be a symmetric uniformly coercive relaxed tensor. Let M_j be bounded nonnegative tensor amplitudes, with distinct positive rates r_j shared throughout the cell, and local Laplace–Carson stiffness C₀+Σ_j M_j s/(s+r_j). Write C_I=C₀+Σ M_j and H(·) for effective static homogenization. For any load E:

* The effective law has a nonnegative relaxation spectrum supported in [r_min/(1+b), r_max] when Σ M_j≤b C₀.
* If M_j≥a_j C₀ with a_j>0, the atom at r_j has exactly mass E:H(M_j):E, and is isolated from all other spectrum. A concrete isolation interval is given below.
* If all M_j are coercive as above, the total mass outside the original rates is exactly E:[H(C_I)−H(C₀)−Σ H(M_j)]:E. That is a static tensor identity; it does not assign extrinsic rates individually.

### Positive realization and global band

Let B u=(M_j^{1/2}u)_j in the direct-sum internal-variable field space and R=diag(r_j). For real s>0 the effective energy equals the simultaneous infimum over compatible u and internal field z of

    <u,C₀u> + ||Bu−z||² + s<z,R^{-1}z>.

Eliminating z first returns the local constitutive stiffness. Eliminating the compatible fluctuation first, about the C_I minimizing strain u_I, gives

    f(s)=f_I−<h,(sI+L)^{-1}h>,
    L=R^{1/2}(I−J)R^{1/2},      h=R^{1/2}Bu_I.

Here J=B i (i* C_I i)^{-1} i* B* and i is the fluctuation inclusion in the underlying L² tensor field space. Since ||Bv||²≤[b/(1+b)]<v,C_I v> on the fluctuation space, 0≤J≤[b/(1+b)]I. Thus R/(1+b)≤L≤R in Loewner order. Subtracting f(0) gives the measure of L on h divided by its spectral rate, a nonnegative relaxation measure with the stated support. No claim is made that every rate in that interval occurs.

### Exact masses and quantitative isolation

For a fixed j with a_j C₀≤M_j≤b_j C₀, put z=s+r_j. The rescaled local pencil z C_local(s) has value −r_j M_j at z=0. It is analytic near this point and its compatible corrector is invertible at z=0 by negative definiteness; its homogenized value there is −r_j H(M_j) (stationarity gives the same corrector as M_j itself). By homogeneity of the corrector, the effective law therefore has residue −r_j H(M_j) at s=−r_j. Since the law is already a positive spectral representation, this is precisely the atom asserted. No continuous or other atomic spectrum can intersect a real interval on which the corresponding subtracted analytic transfer is holomorphic.

For an explicit radius, assume M_k≤b_k C₀ for all k, take g_j=min_{k≠j}|r_k−r_j| (∞ for a single rate), and set

    L_j = 1+b_j+Σ_{k≠j} 3 b_k r_j/|r_k−r_j|,
    δ_j = min(r_j/2, g_j/2, r_j a_j/(2 L_j)).

If |z|≤δ_j, the norm of z C_local(−r_j+z)+r_j M_j in C₀ scaling is at most |z| L_j, bounded by half the inverse-gap coercivity r_j a_j. This is immediate from cancellation of the j pole and |s/(s+r_k)|≤3r_j/|r_j−r_k|. A Neumann inversion on compatible strains gives the punctured-disk isolation. Summing all exactly identified atoms and using the limits H(C_I),H(C₀) gives the extrinsic mass identity. Without uniform coercivity of M_j the isolation argument can fail; no residue assertion in that case is used here.

### Exact two-layer check

For equal scalar layers take C₀=1 in both, r=(1,4), and amplitudes M₁=(1,3), M₂=(2,4). The intrinsic masses are 3/2 and 8/3; H(C_I)=16/3 and H(C₀)=1. Thus extrinsic mass is 1/6. The extra candidate poles of the harmonic mean are at rates (4±√10)/3, one below 1 and one between 1 and 4. These differ from the prescribed rates. This scope is quasistatic linear viscoelasticity, not elastic wave metamaterials or arbitrary microgeometry identification.

Replay: python3 check.py | cmp - replay.txt.
