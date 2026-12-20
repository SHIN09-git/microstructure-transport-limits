# Sharp logarithmic rate-spectrum resolution without a mode-count cap

Author self-check; exact passive-response model with deterministic bounded readout error, not an instrument or experimental claim. Compare the [finite-mode clustered modulus](../viscoelastic-cluster-resolution/README.md). The classical ill-posedness of recovering relaxation spectra motivates the setting; here the distance is specifically W1 of positive rate measures, the observed variable is complex frequency, and upper and lower orders match.

For probability laws μ,ν on fixed [a,b] with 0<a<b, let Tμ(s)=∫s/(s+r)dμ(r). The physical plateau increment has been normalized to 1. For a fixed nondegenerate positive angular frequency interval [ω0,ω1], where ω0>0, suppose the two complex responses differ uniformly by at most ε. Then for 0<ε small,

    W1(μ,ν) ≤ C / log(1/ε).

No faster order is possible even if the same uniform error bound is assumed on the **whole imaginary axis**. No bound on atoms, separation, or absolutely continuous density is assumed. These responses are realizable in scalar parallel constitutive geometry by varying single local rates transversely with the prescribed law and a common positive local increment; the theorem is not itself a mechanism to identify arbitrary heterogeneous geometry.

## Band to exponentially ill-conditioned moments

Write F(s)=(Tμ(s)−Tν(s))/s=∫1/(s+r)d(μ−ν)(r), with removable value at zero. Choose s*>0 so large that sqrt(s*²+ω1²)<s*+a. Choose R strictly between these numbers. The whole band is interior to the disk B(s*,R), which lies away from the singular support [-b,-a]. Throughout the disk |F|≤2/(s*+a−R). On the band |F|≤ε/ω0. Slit the disk along the observed line segment. The subharmonic maximum principle for log |F| bounds it by the logarithmic average of these two boundary bounds, with coefficient on the small bound equal to the harmonic measure of the slit (two banks). This measure is positive throughout the slit domain, which is connected; therefore on a fixed circle |s−s*|=ρ with 0<ρ<s*, its minimum θ is strictly positive. Constants are allowed to depend on the band. Hence sup_circle |F|≤C0 ε^θ.

Set x=1/(s*+r)∈[1/(s*+b),1/(s*+a)]. The order j−1 Taylor coefficient at s* is (-1)^(j−1) the difference of the j-th x moments, by integration of the convergent local geometric series. Cauchy's formula gives moment errors ≤C0 ε^θ ρ^(1−j) for j≥1, and the zeroth moments agree exactly.

## Exponentially ill-conditioned moments to Wasserstein resolution

An anchored 1-Lipschitz function in r transforms to a uniformly bounded Lipschitz function of x, with constant at most (s*+b)². A Lipschitz function on a fixed finite interval has a polynomial approximant of degree at most 2N with uniform error O(1/N) and monomial coefficient sum ≤C1 exp(C2 N). Here is a direct proof sufficient for this bound. Pull back x=c+d cos(t); the composition is uniformly Lipschitz and even periodic. Convolve it with the normalized nonnegative trigonometric polynomial [sin(Nt/2)/sin(t/2)]⁴. Its degree is at most 2N, its integral is at least cN³ by the interval |t|≤1/N, and its unnormalized first distance moment is O(N²) by the envelope min(N,π/|t|)⁴ on [-π,π]. The convolution approximates uniformly to O(1/N), with uniformly bounded Fourier coefficients. Express its cos(kt) as Chebyshev polynomials in (x−c)/d; their coefficient sums grow at most exponentially by the three-term recurrence. Integrating the approximation against μ−ν therefore bounds the dual Lipschitz distance by C/N+C ε^θ exp(C' N). Take N proportional to log(1/ε) with proportionality small enough that the second term is at most C ε^(θ/2). The constants are not frequency-uniform as the band shrinks.

## Matching lower: parity clusters with growing number of positive modes

Choose fixed 0<L≤min(b−a,a) and odd m increasing, then take the parity binomial probability pair on a+k h, h=L/m, as in the finite-mode construction. These are admissible positive passive spectra; W1=h exactly by the alternating cumulative-binomial identity. The uniform normalized transfer error is at most m! h^m/(2^(m−1) a^m) ≤ 2 (L/(2a))^m across all imaginary frequencies. For each ε choose the first odd m with this last bound ≤ε; then h≥c/log(1/ε). This adversarial floor does not rule out improvements from independently replicated measurements with additional statistical assumptions.

Run `python3 check.py | cmp - replay.txt`. Checks the actual complex responses on a rational grid and the certified analytic bounds for exact positive synthetic examples; the grid does not constitute the continuum proof.
