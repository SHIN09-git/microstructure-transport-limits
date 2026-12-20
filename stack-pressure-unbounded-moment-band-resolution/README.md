# An unknown fast-rate tail changes the sharp logarithmic accuracy of a selectable calibration band

Author-side checked theory, not independent review, experiment or priority claim. Combine the [unbounded positive spectral factorization](../stack-pressure-unbounded-spectrum-frequency-threshold/README.md), [weighted W₁ equivalence](../stack-pressure-weighted-spectrum-reweighting/README.md), and [selectable band calibration](../stack-pressure-variable-frequency-spectrum-resolution/README.md). The chosen frequencies must measure the same underlying relaxation spectrum/curvature; no claim for changing battery conditions or usual complex impedance alone.

Suppose λ≥a>0, with no upper bound, and physical rate laws have known p-th moment bounded by a fixed constant strictly greater than a^p, p>1. The curvature multiplier is nonzero bounded away from zero and infinity. For noisy opposite-tone response on any fixed selectable nontrivial compact positive band of squared frequencies s (absolute deterministic error ε), sharp W₁ resolution is

    Θ((log(1/ε))^−min(1,p−1)).

Upper uses O(log(1/ε)) selected frequencies. Lower allows every frequency **in that fixed band**, not frequencies growing unboundedly with ε. Exact quadratic cycle observations satisfy the same consequence by polarization and fixed bounded frequency scaling as in the earlier notes. The extra tail penalty vanishes once p≥2. A first-moment bound alone has no uniform modulus, as shown before.

## Transform and recover compactified moments

Write t=λ², A=a². The probability ρ in t associated to ν has bounded q-th moment for q=(p+1)/2>1, and the metrics W₁(ν) and W₁(ρ in t) are equivalent on the class. Pick s₀ in the calibration band, y=1/(t+s₀) in (0,L], L=1/(A+s₀), and dm=B₀(1−s₀ y)dρ pushed to y. The score factor is bounded above and below. The previous polynomial interpolation in a small fixed neighborhood of s₀ recovers compactified moments through degree N with error e^(-cN)+εe^(CN), by taking a sufficiently large fixed multiple of N interpolation nodes. Its analyticity radius still holds: t≥A, and the transformed kernel has no singularity in a common disk around s₀ even when t is unbounded. Arbitrary polynomials with bounded sup norm on [0,L] and degree ≤N have coefficient 1-norm at most exp(CN) times that norm. Thus bounded polynomial tests of dm with norms growing merely polynomially in N are recovered with exponential precision at a suitable N proportional to log(1/ε).

## Upper: the endpoint scale is 1/N² in y

For any anchored 1-Lipschitz φ(t), truncate its argument at R=N² (enlarge by a fixed factor if necessary). Tail error is O(R^(1−q)) by the moment prior. Set y=L(1−cosθ)/2 and let u_R(θ)=φ(min(t,R))/(1−s₀ y); it is even, periodic, bounded by C R. Write x for angular distance to θ=0 modulo 2π. Then t is comparable to x^−2 near zero and the local slope of u_R is bounded by C(1+x^−3), also through the truncation corner (a Lipschitz bound suffices). Convolve with the normalized positive even trigonometric Jackson kernel of degree ≤N, using a fixed even power of a sine-quotient of order comparable to N. It has first absolute moment O(1/N) and pointwise bound C N(1+N|θ|)^−4 or faster (absolute value in the principal angular range). The result is a cosine polynomial, hence polynomial in y, of sup norm ≤CR.

At a point of distance x≥1/N, split convolution shifts at x/2. Smaller shifts use the local slope bound; the larger shifts can be bounded by 2CR times the kernel tail C(Nx)^−3. Both give O(N^−1(1+x^−3)); for x<1/N use only O(R). Thus pointwise error is O(min(R,(1+t^(3/2))/N)), and integrating yields O(N^−min(1,2(q−1))) by splitting at t=N² and using the q-th moment on both parts. Polynomial moment errors are exponentially small on this chosen degree, as above, and the constant test also handles B₀ normalization. Taking N proportional to log(1/ε) proves the upper. The construction uses localized endpoint approximation, not a globally Lipschitz inverse of y↦t.

## Lower: finite band can miss a tail packet at t≈N²

For q≥3/2 the compact-support inverse-log lower from the previous note applies within any sufficiently small allowed support interval above A. For 1<q<3/2, use θ∈[0,π] with the above cosine coordinate. Choose fixed integers J≥2 and l>q−1/2, and an integer k>J+l+1. Define the real even trigonometric polynomial

    g_N(θ) = N [sin(Nθ/2)/(N sin(θ/2))]^(2J) (1−cos(Nθ))^l cos(kNθ).

The envelope has degree at most J(N−1)+lN. Modulation therefore gives no frequencies ≤N; all integrals against polynomial tests in y of degree ≤N vanish. On the scale x=Nθ, g_N(x/N)/N tends to the nonzero packet [sin(x/2)/(x/2)]^(2J)(1−cos x)^l cos(kx). The bounds |sine quotient|≤C/(1+x), |1−cos x|≤C min(1,x²), and t≤Cθ^−2 give ∫t^q |g_N(θ)| dθ≤C N^(2q), and ∫|g_N|≤C.

Push the signed perturbation c N^−2q g_N dθ into t and add its positive and negative parts separately to the same suitable mass at A; the masses agree by zero constant mode and c>0 is a small prior-dependent constant. These probabilities have bounded q-th moment and satisfy the physical p-moment prior after inverse reweighting: q_ν(λ)≥a/2 in that inverse gives dν≤(λ/a)dρ in raw λ, so ∫(λ^p−a^p)dν≤a^−1∫(t^q−A^q)dρ. The frequency kernel (1−s₀ y)/(1+(s−s₀)y) is analytic uniformly on a fixed neighborhood of [0,L] for s in the given compact positive band. Polynomial approximation at degree N therefore gives response differences O(e^−c'N) by exact moment cancellation (the total variation is bounded). Take N proportional to log(1/ε) with a large enough constant for indistinguishability.

To see their W₁ distance, choose a smooth nonnegative test χ(t/N²) supported in a small interval of t/N² corresponding to a fixed x interval where the limiting packet is positive. The map t(x/N)/N² tends locally to 4/(L x²), strictly monotone, and χ can be chosen with bounded derivative. The Lipschitz test N²χ(t/N²), divided by its derivative bound, pairs with the signed perturbation by a positive constant times N^(2−2q) for all large N (convergence on that compact x interval). This matches the upper at q<3/2. Finally 2(q−1)=p−1 and the weighted metric equivalence transfers the term to physical rates.

Run python3 check.py and compare stdout with replay.txt. The checker verifies sample Fourier degree bookkeeping and exponent conversion exactly; no experiment or synthetic finite fit supports the asymptotic claim.
