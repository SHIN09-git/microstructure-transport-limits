# Quantitative contrast extrapolation from a finite calibrated band

Author-checked research note; not peer reviewed. In the [isotropic log-phase representation](../isotropic-viscoelastic-finite-contrast-aliases/README.md), define

    M(x)=∫₀¹ θ(v)/(1−x v²) dv,   0≤θ≤1, ∫θ=f,
    x=[(1−z)/(1+z)]².

For z<1, log h(z)=−2√x M(x); z>1 follows by reciprocity. Fix accessible x∈[0,b] and target x* with 0<b<x*<1. Assume uniform **additive error η in the normalized M readings**, not uncalibrated raw impedance. The bounds below give distinct upper and lower exponents; they do not claim the minimax exponent is determined.

### Finite-sample upper bound

Map x=b(1+y)/2; set y*=2x*/b−1, y₁=2/b−1, and ρ_j=y_j+√(y_j²−1). Interpolating the noisy M data on N Chebyshev root nodes in this available interval yields error at the target bounded by

    C[(ρ*/ρ₁)^N + η ρ*^N].

For the elementary kernel with t=v², its Chebyshev coefficients in y decay at least as C_b ρ₁^{-n}, uniformly in t∈[0,1]. Indeed its pole is at 2/(bt)−1 (or is absent when t=0), and the geometric coefficient formula for (a−y)^{-1} has prefactor 1/√(1−bt) after rescaling; this is bounded by 1/√(1−b). Integration against θ preserves the bound. Truncate the exact Chebyshev series at degree N−1. Its tail on the node interval is O(ρ₁^{-N}) and its tail at the target is O((ρ*/ρ₁)^N). The discrete cosine formula for interpolation at the N roots bounds each coefficient from node errors by twice their sup norm. At y*>1, |T_n(y*)|≤ρ*^n, so the geometric sum of amplified errors is O((η+ρ₁^{-N})ρ*^N). This proves the claim. Choosing N of order log(1/η)/log ρ₁ gives a Hölder upper exponent 1−log ρ*/log ρ₁.

### Uniform-band lower construction

Let θ_±(v)=f±ε P_{2N}(v), where P_{2N} is the Legendre polynomial and ε>0 is fixed below min(f,1−f). These share the volume fraction and stay between zero and one. Their M difference on [0,b] is bounded by its difference at b: the kernel's power series in x has coefficients ∫₀¹ v^{2j}P_{2N}(v)dv, zero for j<N and nonnegative thereafter by Rodrigues integration by parts.

For 0<x<1 put a=1/√x and
     
    Q_n(a)= (1/2)∫_{−1}¹ P_n(v)/(a−v) dv.

The difference of M at x is 2ε a Q_{2N}(a) by parity and partial fractions. Rodrigues integration gives
     
    Q_n(a)=∫_{−1}¹ [ (1−v²)/(2(a−v)) ]^n dv/[2(a−v)].

For fixed a>1, the smooth integrand base has a unique nondegenerate maximum at v=a−√(a²−1), with value v there. A Gaussian-sized neighborhood provides the lower Laplace bound and the quadratic cap plus exponentially smaller tails the corresponding upper bound. Hence, putting R(x)=( (1+√(1−x))/√x )²,

    |M_+(x)−M_−(x)| ≍ ε N^{-1/2} R(x)^{-N}.

At an input error scale η_N comparable to ε N^{-1/2}R(b)^{-N}, the pair cannot be separated by any probe in the entire accessible interval (the error can report their midpoint), yet the target gap is of order ε N^{-1/2}R(x*)^{-N}. This yields the lower power log R(x*)/log R(b), with the indicated polynomial-in-N factor. It applies even to adaptive points in the available band. To obtain realizations in the coated-disk/laminate closure, approximate each θ by binary interval phases matching its mass on fine cells. The continuous kernel is uniformly continuous on v∈[0,1], x∈[0,x*], so this can preserve both bounds with arbitrarily small fixed slack at each N; the preceding finite-data theorem also gives exact matches of independently specified finitely many moments in this class.

This is calibrated contrast extrapolation, not analytic continuation through measured rheological resonances. Both power estimates are about material-model inputs and do not validate a specific measurement geometry.

Replay: python3 check.py | cmp - replay.txt. The checker verifies first vanished and positive moments in an exact Legendre example and distinguishes the two powers.
