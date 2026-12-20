# Reciprocal symmetry improves phase-activation extrapolation in a plane

Author-checked, not independently reviewed or measured. Builds on the [sharp directional extrapolation rate](https://github.com/SHIN09-git/microstructure-transport-limits/blob/3524796d1c239249641b564ab476434b18df571c/arrhenius-extrapolation-harmonic-measure/README.md) and [exact planar isotropic realization](https://github.com/SHIN09-git/microstructure-transport-limits/blob/72ded40748d72960061349d9be472d24ae4ef26e/arrhenius-planar-isotropic-switches/README.md). The new assumption is a two-dimensional composite with scalar effective tensor for all contrasts (C4 symmetry suffices). The scalar phase conductivities and diagnostic variables remain those of the earlier papers. The reflection effect is not valid for a general 3D polycrystal or for merely one isotropic data point.

For fixed 0<f<1, deterministic normalized conductivity errors ≤δ on a nontrivial band [A,B], and target x₀>0 other than 1, define z=(sqrt(x)−1)/(sqrt(x)+1), v=z², J={v(x): x∈[A,B]} (always a closed interval), and v₀=v(x₀). In this exactly planar-isotropic class the optimal worst-case error for w(x₀) is of order

    δ log(1/δ)               if v₀ is interior to J,
    δ [log(1/δ)]²            if v₀ is an endpoint of J,
    δ^ω_J(v₀) log(1/δ)       if v₀ is outside J,

where ω_J is harmonic measure of the slit J in the unit disk of the v plane. The endpoint case only concerns v₀>0, since x₀=1 is excluded and gives known w=f. The lower comparisons have exact isotropic finite periodic realizations in closure with the same fraction f. These are deterministic uncertainty rates for an entire band, not experimental sample-cost claims.

## Even observation coordinate

Planar duality gives k(1/x)=1/k(x); in the z disk the bounded transform G(z)=(sqrt(k)−1)/(sqrt(k)+1) is odd. Thus C(v)=G(z)² is a bounded holomorphic function of v in the unit disk. Positive real data give C values throughout J; two conductors consistent with the same readings differ by O(δ) in C on J, because the square-root fractional transform and squaring are uniformly Lipschitz on the known positive range of real k over this band. The target expression is

    w(x₀) = (1−z₀²) z₀ C'(v₀)/[ G(z₀) (1−C(v₀)) ].

This follows from the derivative of k=((1+G)/(1−G))², x dz/dx=(1−z²)/4, and C'_v=G G'_z/z. At x₀≠1 and fixed f∈(0,1), the Wiener bounds give a strictly positive lower bound on |G(z₀)| and distinguish its sign: k>1 if x₀>1 and k<1 if x₀<1. Also |G(z₀)|≤|z₀|<1. Hence C and its derivative control the share, with fixed constants.

For interior v₀ use the Chebyshev polynomial approximation of the inside-band note on J. At an endpoint use the same approximation and Markov's polynomial derivative inequality ||p'||∞≤n²||p||∞ in normalized interval coordinates; the analytic tail derivative is O(n²ρ^(-n)). Choosing n of order log(1/δ) gives the first two bounds. For exterior v₀ the slit harmonic estimate and shrinking Cauchy circle of the directional extrapolation note apply verbatim to C, giving the third upper bound.

## Matching physical lower comparisons

Use k_±=x^f exp(±c P(z)) with odd P and P'(0)=0. Its reciprocal identity is exact, and the positive harmonic-laminate spectral proof applies for sufficiently small bounded-imaginary perturbations; exact C4 realizability then follows from the prior note, preserving the fraction. Difference of the target shares is exactly 2c x₀|dz/dx| |P'(z₀)| for these ideal responses. After taking finite approximations, preserve a fixed part of the separation and keep the band value gap below 2δ.

For the interior and endpoint cases choose P(z)=δ z³ T_m(ξ(v)), where ξ maps J onto [−1,1]. On the measured band |P|≤δ, whereas the derivative term from T_m' is of order δ m at an interior target for at least one of two consecutive large m, and exactly of order δ m² at a nonzero endpoint. The lower-order term from differentiating z³ cannot cancel the growing term. As before take m of order log(1/δ) with a sufficiently small proportionality factor to bound the analytic perturbation and its disk derivative; use the fixed positive-volume sector margin to ensure spectral positivity. The Chebyshev argument does not require both original reciprocal points to be measured.

For exterior v₀ use the annular reflected functions S_m(v) from the directional slit proof, now for the slit J in the v disk, and put P(z)=z³ S_m(z²). They are uniformly bounded on the z disk, odd, O(r^m) on the measured contrast set, and |P'(z₀)|≥c m |Φ(v₀)|^m (z₀≠0). The uniform sector bound for bounded analytic real-symmetric perturbations from that proof again applies. Its spectral synthesis and C4 isotropization give finite alternative cells, and choosing r^m of order δ yields the stated lower rate. In each case the midpoint noisy curve is indistinguishable. The matching proof does not assume the effective tensors of approximate directional seeds are exactly reciprocal scalar curves; they are isotropized and converge to the reciprocal comparisons.

## Interpretation in ordinary contrast coordinates

If the reciprocal contrast 1/x₀ lies strictly inside [A,B], the target is effectively inside the band despite being physically outside it; indeed w(x₀)=w(1/x₀). If neither x₀ nor its reciprocal lies in the band, then ω_J(z₀²) is the harmonic measure in the z disk of the union I ∪ (−I): composition preserves harmonicity and has the stated boundary values, even at the branch point when it lies in the domain. Thus a nonsymmetric band may yield a stronger continuation exponent than in the anisotropic class. This is a symmetry-enabled inference rule, not an assumption that any particular specimen has passed a symmetry test.

Run python3 check.py and compare replay.txt for the reciprocal map, the target identity and the interior/endpoint/exterior classification. It is not a numerical material benchmark.
