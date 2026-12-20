# Superpolynomial depth ambiguity for full two-face data, without exact matched layers

Author-checked continuum theorem, not peer reviewed or a device test. The [exact two-face classification](https://github.com/SHIN09-git/microstructure-transport-limits/blob/b623eb10cf2dd2088f69bb59d9f4e8988bd1ed99/two-face-electrical-layer-identifiability/README.md) and [finite exact schedule](https://github.com/SHIN09-git/microstructure-transport-limits/blob/f3d0e826236becebe70c24482b1847cf5463354f/finite-electrical-mode-schedule/README.md) do not imply a noise-robust inverse. Classical [Thue–Morse optical stacks](https://doi.org/10.1103/PhysRevB.55.3543) supply a familiar word/transfer recursion; here use its commutator cancellation and passive electric screening to obtain a uniformly quantified inverse lower example for all lateral wavenumbers.

Fix total thickness H, a common exterior collar of fixed thickness a>0 at each end, and any bounded temporal band [0,Ω]. The variable interior has thickness h=H−2a>0. Fix two distinct positive **isotropic** conductivities and a common positive scalar permittivity; use these two materials inside, with the same fixed positive exterior material on each side of both specimens. There are pairs of even generations n→∞ with 2^n initially equal subintervals of thickness h/2^n such that:

* the materials disagree at almost every depth of the variable interior, so their conductivity L¹ distance is exactly h times the contrast; exterior data, amounts and all depth moments up to degree n−1 are equal;
* the two word profiles are not reflections of each other, and no rearrangement within an impedance-matched run explains their difference;
* despite exact noiseless identifiability, their measured matrices can satisfy

    sup_{k≥0, 0≤ω≤Ω} ||Λ_A(k,ω)−Λ_B(k,ω)||/(1+k) ≤ C exp(−c n²).

Here Λ is the two-face potential-to-current mode symbol and c,C>0 do not depend on n. This proves no uniform modulus of recovery in L¹ without restrictions on the smallest internal layer, even for both faces and all spatial modes with a fixed positive constituent contrast. As a function of subinterval count J=2^n the discrepancy is superpolynomially small. The temporal band is fixed and no physical instrument accuracy is asserted.

## Word moments and transfer cancellation

Let U_0=A, V_0=B and U_(j+1)=U_j V_j, V_(j+1)=V_j U_j. They are bitwise complements; for even n each word is individually a palindrome, so the pair is not related by simply reversing depth. For subinterval index l, the coefficient difference of labels is (−1)^(binary digit sum of l). Its exponential generating sum equals ∏_{j=0}^{n−1}(1−exp(2^j z)), showing equality through polynomial depth degree n−1. Including uniform cell width and a common translation multiplies by a common analytic factor, preserving these zeros. For isotropic materials the unordered conductivity pairs {a_A,a_A} and {a_B,a_B} are different, so exact stack classification distinguishes the profiles; merging consecutive identical letters just merges their lengths.

At k≥0 write t=1+k and transfer the scaled state (u,N u'/t). The first-order system on each material has matrix G with entries 0, t/N, k² T/t, 0 as appropriate. Uniformly in the temporal band, ||G||≤C₀t by positive real ellipticity and bounded coefficient magnitudes. Keep the microscopic width δ=h 2^(−n) fixed while applying the n word recursions. A length L block transfer has ||M||≤exp(C₀ t L) and ||M−I||≤C₀ t L exp(C₀tL), by the first-order equation. The first two single-cell transfers differ by at most 2C₀tδ exp(C₀tδ). At each step the difference is the commutator of the previous two matrices (sign is immaterial); writing one as I plus its deviation bounds it by 2||M−I|| times the previous difference. With L=2^(j−1)δ at step j, multiplication gives an interior difference at most

    exp(C₁ t h) (C₂ t h)^(n+1) 2^(−n(n+3)/2).

Indeed the product uses δ^(n+1) times 2^(n(n−1)/2); factors such as 2^n are absorbed into C₂^(n+1). Shared exterior collar transfer multiplies the bound by at most exp(C₃t H). Passing from full transfer M to Λ/t costs at most another C exp(C₄t H), as we now justify.

With real parts of T,N uniformly positive, the Dirichlet variational estimate gives E(u)=∫(|u'|²+k²|u|²)≤C t |g|² for any pair of boundary voltages g, by using independent endpoint liftings on width comparable to min(H/3,1/t), solving for the homogeneous-boundary correction by coercivity, and testing with that correction. Boundary currents have magnitude at most C t|g| by the same liftings and Cauchy–Schwarz. M_12 is nonzero by uniqueness for homogeneous two-face boundary voltages. The solution with initial state (0,1) has g=(0,M_12) and left entering current −t, so |M_12|≥C⁻¹. The normalized Dirichlet-to-Neumann entries are M_11/M_12, M_22/M_12 and −1/M_12 (det M=1). The claimed exponential Lipschitz factor follows using the uniform denominator lower bound and transfer norm.

Choose a sufficiently small fixed α>0 and apply this bound for k≤α n². Its logarithm is at most −(log 2)n²/2 + C₅ α n² + O(n log n), below −c₁ n² for sufficiently large n.

## High-k screening closes the whole-band estimate

Energy decay away from either outer face is uniform in all these passive coefficients. Put E(s)=∫_{s<z<H−s} (|u'|²+k²|u|²). Test the weak equation with χ² conjugate u, using a cutoff that is zero before depth s from each face and one after s+ell. Taking real parts and absorbing the cross term gives E(s+ell)≤C/(k ell)² E(s) for k>0 whenever the retained region is nonempty. Choose ell=A/k with A sufficiently large to make this factor at most 1/2, and iterate up to the common collar width a. The global Dirichlet energy estimate then gives E(a)≤C t exp(−c k a)|g|² for all large k. The complex-coefficient bilinear identity for the difference of two flux boundary maps now pairs the solutions for their two prescribed voltages, with coefficient differences supported only in the variable interior. Cauchy–Schwarz and the two decay bounds yield ||Λ_A−Λ_B||/t ≤ C exp(−c k a). For k>α n² this completes the uniform bound. No complex geometric-optics or reflectionless assumption is involved.

## Reproduction

Run `python3 check.py | cmp - replay.txt`. It checks the vanishing depth moments and the first transfer coefficient that can differ in a simple exact two-matrix diagnostic. The analytical transfer, elliptic coercivity and screening estimates above supply the continuum result; the toy polynomial matrices are not measurements or a numerical Stokes/electrical model of a specimen.
